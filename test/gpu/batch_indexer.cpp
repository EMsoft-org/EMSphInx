/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                     *
 * This package is free software; you can redistribute it and/or       *
 * modify it under the terms of the GNU General Public License as      *
 * published by the Free Software Foundation; either version 2 of the  *
 * License, or (at your option) any later version.                     *
 *                                                                     *
 * This program is distributed in the hope that it will be useful,     *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of      *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the       *
 * GNU General Public License for more details.                        *
 *                                                                     *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

//Checks the batched (GPU) indexing orchestration in gpu/indexer_gpu.hpp against
//Indexer::indexImage WITHOUT a GPU: this translation unit provides a host
//implementation of the gpu::Engine interface (built on the CPU correlators, with
//the same peak search semantics as the CUDA kernels) and is linked instead of
//the CUDA library. Covers sub batching, multiple phases, normalized and
//unnormalized correlation, per pattern refinement flags, pseudo symmetry, and
//result ordering / conversion.

#include <iostream>
#include <random>

#include "sht/square_sht.hpp"
#include "sht/sht_xcorr.hpp"
#include "sht/wigner.hpp"
#include "gpu/indexer_gpu.hpp"
#include "gpu/xcorr_math.hpp"

typedef double Real;
using namespace emsphinx;
namespace gm = emsphinx::gpu::math;

////////////////////////////////////////////////////////////////////////
//               host implementation of the GPU interface             //
////////////////////////////////////////////////////////////////////////

#include "host_engine.hpp"

////////////////////////////////////////////////////////////////////////
//                 minimal image processor / projector                //
////////////////////////////////////////////////////////////////////////

//'images' are a single pixel holding the index of a precomputed spherical function
struct IdProcessor : public ImageProcessor<Real> {
	void process(uint8_t  const * const im, Real * const buf) {buf[0] = im[0];}
	void process(uint16_t const * const im, Real * const buf) {buf[0] = im[0];}
	void process(float    const * const im, Real * const buf) {buf[0] = im[0];}
	size_t numPix() const {return 1;}
	std::unique_ptr< ImageProcessor<Real> > clone() const {return std::unique_ptr< ImageProcessor<Real> >(new IdProcessor(*this));}
};

struct TableProjector : public BackProjector<Real> {
	std::shared_ptr< std::vector< std::vector<Real> > > fns;
	TableProjector(std::shared_ptr< std::vector< std::vector<Real> > > f) : fns(f) {}
	Real unproject(Real * const im, Real * const sph, Real * const iq) {
		const std::vector<Real>& f = fns->at((size_t)im[0]);
		std::copy(f.begin(), f.end(), sph);
		if(iq) *iq = im[0] + 1;
		return 1;
	}
	std::array<Real, 4> northPoleQuat() const {return std::array<Real, 4>({Real(0.9), Real(0.1), Real(-0.3), Real(0.2)});}
	std::unique_ptr< BackProjector<Real> > clone() const {return std::unique_ptr< BackProjector<Real> >(new TableProjector(*this));}
};

std::vector< std::complex<Real> > randomHarmonics(const size_t bw, const bool mir, const size_t nf, std::mt19937_64& gen) {
	std::normal_distribution<Real> dist(0, 1);
	std::vector< std::complex<Real> > alm(bw * bw, std::complex<Real>(0));
	for(size_t m = 0; m < bw; m++) {
		if(0 != m % nf) continue;
		for(size_t j = m; j < bw; j++) {
			if(mir && (m + j) % 2 != 0) continue;
			const Real s = Real(1) / (1 + j);
			alm[m * bw + j] = std::complex<Real>(dist(gen) * s, 0 == m ? 0 : dist(gen) * s);
		}
	}
	return alm;
}

int main() {
	const size_t bw  = 24;
	const size_t num = 11;//not a multiple of the emulated batch size
	const size_t nRes = 3;
	std::mt19937_64 gen(7);
	const size_t dim = bw + (bw % 2 == 0 ? 3 : 2);
	square::DiscreteSHT<Real> sht(dim, bw, square::Layout::Legendre);
	std::vector<Real> sph(dim * dim * 2);

	//window and phases (normalized with symmetry + unnormalized without)
	std::vector< std::complex<Real> > mlm(bw * bw);
	{
		std::vector< std::complex<Real> > w(bw * bw, 0);
		std::vector< std::complex<Real> > r = randomHarmonics(4, false, 1, gen);
		for(size_t m = 0; m < 4; m++) for(size_t j = m; j < 4; j++) w[m * bw + j] = r[m * 4 + j];
		w[0] += Real(1.5);
		sht.synthesize(w.data(), sph.data());
		for(Real& v : sph) v = v > 0 ? Real(1) : Real(0);
		sht.analyze(sph.data(), mlm.data());
	}
	std::vector< std::vector< std::complex<Real> > > refs;
	std::vector< std::unique_ptr< sphere::PhaseCorrelator<Real> > > corrs;
	refs.push_back(randomHarmonics(bw, true, 4, gen));
	{
		std::vector< std::complex<Real> > flm2(bw * bw);
		sht.synthesize(refs.back().data(), sph.data());
		for(Real& v : sph) v *= v;
		sht.analyze(sph.data(), flm2.data());
		corrs.emplace_back(new sphere::NormalizedCorrelator<Real>(bw, refs.back().data(), flm2.data(), true, 4, mlm.data()));
	}
	refs.push_back(randomHarmonics(bw, false, 1, gen));
	corrs.emplace_back(new sphere::UnNormalizedCorrelator<Real>(bw, std::make_shared< std::vector< std::complex<Real> > >(refs.back()), false, 1));

	//spherical functions for each 'pattern'
	auto fns = std::make_shared< std::vector< std::vector<Real> > >();
	std::uniform_real_distribution<Real> uDist(-1, 1);
	for(size_t i = 0; i < num; i++) {
		Real eu[3] = {uDist(gen) * 3, std::fabs(uDist(gen)) * Real(2.8) + Real(0.1), uDist(gen) * 3};
		std::vector< std::complex<Real> > g(bw * bw);
		wigner::rotateHarmonics(bw, refs[i % 2].data(), g.data(), eu);
		std::vector< std::complex<Real> > noise = randomHarmonics(bw, false, 1, gen);
		for(size_t j = 0; j < g.size(); j++) g[j] += noise[j] * Real(0.1);
		sht.synthesize(g.data(), sph.data());
		fns->push_back(sph);
	}

	//indexers (with pseudo symmetry on the first phase)
	std::unique_ptr< ImageProcessor<Real> > prc(new IdProcessor());
	std::unique_ptr< BackProjector <Real> > prj(new TableProjector(fns));
	Indexer<Real> cpu(bw, prc->clone(), prj->clone(), corrs);
	Indexer<Real> bat(bw, prc->clone(), prj->clone(), corrs);
	const xtal::Quat<Real> ps0(Real(0.7071067811865476), 0, 0, Real(0.7071067811865476));
	const xtal::Quat<Real> ps1(Real(0.9238795325112867), Real(0.3826834323650898), 0, 0);
	cpu.pSym[0] = {ps0, ps1};
	bat.pSym[0] = {ps0, ps1};

	gpu::Options opt;
	gpu::EnginePool<Real> pool(bat, opt);
	gpu::BatchIndexer<Real> bi(bat, pool, 0);

	std::vector<float> imgs(num);
	std::vector<float*> pats;
	std::vector<char> ref;
	for(size_t i = 0; i < num; i++) {
		imgs[i] = (float)i;
		pats.push_back(&imgs[i]);
		ref.push_back(i % 3 != 1);//mix of refined and interpolated
	}

	std::vector< Result<Real> > resB(num * nRes);
	std::vector<char> ok;
	bi.indexBatch(pats, ref, resB.data(), nRes, ok);

	int failures = 0;
	Real worst = 0;
	for(size_t i = 0; i < num; i++) {
		std::vector< Result<Real> > resC(nRes);
		cpu.indexImage(pats[i], resC.data(), nRes, 0 != ref[i]);
		if(!ok[i]) {++failures; std::cout << "pattern " << i << " not indexed\n"; continue;}
		for(size_t k = 0; k < nRes; k++) {
			const Result<Real>& c = resC[k];
			const Result<Real>& b = resB[i * nRes + k];
			Real d = std::fabs(c.corr - b.corr) + std::fabs(c.iq - b.iq);
			for(int j = 0; j < 4; j++) d += std::fabs(c.qu[j] - b.qu[j]);
			if(c.phase != b.phase) d += 1;
			worst = std::max(worst, d);
			if(d > 1e-12) {
				++failures;
				std::cout << "pattern " << i << " result " << k << " mismatch: cpu (" << c.corr << ", " << c.phase << ") batch (" << b.corr << ", " << b.phase << ")\n";
			}
		}
	}
	std::cout << "max difference between batched and per pattern indexing: " << worst << '\n';
	std::cout << (failures ? "FAILED\n" : "batched indexing matches Indexer::indexImage\n");
	return failures ? 1 : 0;
}
