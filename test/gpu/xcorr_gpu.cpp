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

//End to end check of the CUDA backend against the CPU cross correlators (requires a GPU).
//usage: TestGpuXCorr [bandwidth=53] [patterns=64] [device=0]
//exit code 0: pass, 1: fail, 77: skipped (no GPU)

#include <chrono>
#include <iostream>
#include <iomanip>
#include <random>
#include <string>
#include <vector>

#include "sht/square_sht.hpp"
#include "sht/sht_xcorr.hpp"
#include "sht/wigner.hpp"
#include "gpu/indexer_gpu.hpp"

typedef double Real;
using namespace emsphinx;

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

int main(int argc, char* argv[]) {
	const size_t bw  = argc > 1 ? std::stoul(argv[1]) : 53;
	const size_t num = argc > 2 ? std::stoul(argv[2]) : 64;
	const int    dev = argc > 3 ? std::stoi (argv[3]) : 0;
	const bool   low = argc > 4 && std::string(argv[4]) == "float";//mixed precision engine
	if(!gpu::available() || gpu::deviceCount() < 1) {
		std::cout << "no CUDA device available, skipping\n";
		return 77;
	}
	std::cout << "device   : " << gpu::deviceDescription(dev) << '\n';
	std::cout << "bandwidth: " << bw << ", patterns: " << num << (low ? ", mixed precision (single precision cross correlation grid)" : "") << '\n';

	std::mt19937_64 gen(42);
	const size_t dim = bw + (bw % 2 == 0 ? 3 : 2);
	square::DiscreteSHT<Real> sht(dim, bw, square::Layout::Legendre);
	std::vector<Real> sph(dim * dim * 2);

	//binary window function (positive region of a random smooth function)
	std::vector< std::complex<Real> > mlm(bw * bw);
	{
		std::vector< std::complex<Real> > w = randomHarmonics(std::min<size_t>(bw, 6), false, 1, gen);
		std::vector< std::complex<Real> > wb(bw * bw, 0);
		for(size_t m = 0; m < std::min<size_t>(bw, 6); m++) for(size_t j = m; j < std::min<size_t>(bw, 6); j++) wb[m * bw + j] = w[m * std::min<size_t>(bw, 6) + j];
		wb[0] += Real(1.5);
		sht.synthesize(wb.data(), sph.data());
		for(Real& v : sph) v = v > 0 ? Real(1) : Real(0);
		sht.analyze(sph.data(), mlm.data());
	}

	//two phases: normalized (cubic like symmetry) and unnormalized (no symmetry)
	std::vector< std::unique_ptr< sphere::PhaseCorrelator<Real> > > corrs;
	std::vector< std::vector< std::complex<Real> > > refs;
	{
		refs.push_back(randomHarmonics(bw, true, 4, gen));
		std::vector< std::complex<Real> > flm2(bw * bw);
		sht.synthesize(refs.back().data(), sph.data());
		for(Real& v : sph) v *= v;
		sht.analyze(sph.data(), flm2.data());
		corrs.emplace_back(new sphere::NormalizedCorrelator<Real>(bw, refs.back().data(), flm2.data(), true, 4, mlm.data()));

		refs.push_back(randomHarmonics(bw, false, 1, gen));
		auto flm = std::make_shared< std::vector< std::complex<Real> > >(refs.back());
		corrs.emplace_back(new sphere::UnNormalizedCorrelator<Real>(bw, flm, false, 1));
	}

	//patterns: rotated references + noise (alternate phases)
	std::vector< std::complex<Real> > spec(num * bw * bw);
	std::uniform_real_distribution<Real> uDist(-1, 1);
	for(size_t i = 0; i < num; i++) {
		Real eu[3] = {uDist(gen) * 3, std::fabs(uDist(gen)) * Real(2.8) + Real(0.1), uDist(gen) * 3};
		wigner::rotateHarmonics(bw, refs[i % 2].data(), spec.data() + i * bw * bw, eu);
		std::vector< std::complex<Real> > noise = randomHarmonics(bw, false, 1, gen);
		for(size_t j = 0; j < bw * bw; j++) spec[i * bw * bw + j] += noise[j] * Real(0.1);
	}

	//GPU setup
	std::vector< gpu::PhaseSpec<Real> > specs;
	{
		//reuse the indexer's extraction logic without building a full Indexer
		for(const auto& c : corrs) {
			gpu::PhaseSpec<Real> s;
			if(auto nc = dynamic_cast<sphere::NormalizedCorrelator<Real> const*>(c.get())) {
				s.flm .assign(nc->ncLut->flm .begin(), nc->ncLut->flm .end());
				s.flm2.assign(nc->ncLut->flm2.begin(), nc->ncLut->flm2.end());
				s.mlm .assign(nc->ncLut->mlm .begin(), nc->ncLut->mlm .end());
				s.rDen = nc->ncLut->rDen;
				s.mirror = nc->ncLut->mr; s.nFold = nc->ncLut->nf; s.normalized = true;
			} else {
				auto uc = dynamic_cast<sphere::UnNormalizedCorrelator<Real> const*>(c.get());
				s.flm = *uc->flm; s.mirror = uc->fMr; s.nFold = uc->fNf; s.normalized = false;
			}
			specs.push_back(s);
		}
	}
	const gpu::Tables<Real> tbl = gpu::buildTables<Real>(bw);
	auto data = gpu::makeDeviceData<Real>(dev, tbl, specs, low);
	gpu::Engine<Real> eng(data);
	std::cout << "GPU batch: " << eng.maxBatch() << '\n';
	const size_t slP = eng.cubeSize();
	const size_t nPh = corrs.size();

	int failures = 0;
	for(int ref = 0; ref < 2; ref++) {
		//CPU reference
		std::vector<Real> cpuCorr(num * nPh), cpuEu(num * nPh * 3);
		auto t0 = std::chrono::steady_clock::now();
		for(size_t i = 0; i < num; i++) for(size_t p = 0; p < nPh; p++) cpuCorr[i * nPh + p] = corrs[p]->correlate(spec.data() + i * bw * bw, cpuEu.data() + (i * nPh + p) * 3, 1 == ref);
		auto t1 = std::chrono::steady_clock::now();

		//GPU
		std::vector<Real> gpuCorr(num * nPh), gpuEu(num * nPh * 3);
		for(size_t b0 = 0; b0 < num; b0 += eng.maxBatch()) {
			const size_t nb = std::min(eng.maxBatch(), num - b0);
			std::vector< gpu::Peak<Real> > pk(nb * nPh);
			eng.correlate(spec.data() + b0 * bw * bw, nb, pk.data());
			std::vector< gpu::RefineJob<Real> > jobs;
			for(size_t b = 0; b < nb; b++) {
				for(size_t p = 0; p < nPh; p++) {
					Real* eu = gpuEu.data() + ((b0 + b) * nPh + p) * 3;
					gpuCorr[(b0 + b) * nPh + p] = gpu::interpPeak(pk[b * nPh + p], slP, eu);
					gpu::RefineJob<Real> j;
					j.pattern = (uint32_t)b; j.phase = (uint32_t)p; std::copy(eu, eu + 3, j.eu);
					jobs.push_back(j);
				}
			}
			if(ref) {
				eng.refine(jobs.data(), jobs.size());
				for(const auto& j : jobs) {
					gpuCorr[(b0 + j.pattern) * nPh + j.phase] = j.corr;
					std::copy(j.eu, j.eu + 3, gpuEu.data() + ((b0 + j.pattern) * nPh + j.phase) * 3);
				}
			}
		}
		auto t2 = std::chrono::steady_clock::now();

		//compare
		Real worstC = 0, worstE = 0;
		size_t mismatch = 0;
		for(size_t i = 0; i < num * nPh; i++) {
			const Real dc = std::fabs(cpuCorr[i] - gpuCorr[i]) / std::max(std::fabs(cpuCorr[i]), Real(1e-12));
			Real de = 0;
			//a phase with n fold rotational symmetry about z has n equally high peaks, 2 pi / n apart in alpha
			//(or gamma): rounding can pick a different one, which is the same orientation
			const Real per = Real(2) * emsphinx::Constants<Real>::pi / (Real)std::max<size_t>(1, specs[i % nPh].nFold);
			for(int k = 0; k < 3; k++) {
				Real d = std::fabs(cpuEu[i * 3 + k] - gpuEu[i * 3 + k]);
				if(1 != k) {
					d = std::fmod(d, per);
					d = std::min(d, per - d);
				}
				de = std::max(de, d);
			}
			worstC = std::max(worstC, dc);
			worstE = std::max(worstE, de);
			//single precision grid: peak values carry ~1e-6 relative rounding, interpolated orientations a
			//small fraction of a grid cell; refinement (double precision) converges to within its tolerance
			const Real tolC = low ? (ref ? Real(1e-5) : Real(1e-4)) : Real(1e-6);
			const Real tolE = low ? Real(1e-3) : Real(1e-6);
			if(dc > tolC || de > tolE) ++mismatch;
		}
		const double tc = std::chrono::duration<double>(t1 - t0).count();
		const double tg = std::chrono::duration<double>(t2 - t1).count();
		std::cout << (ref ? "refined     " : "interpolated") << ": max rel corr err " << worstC << ", max euler err " << worstE << ", mismatches " << mismatch << '/' << num * nPh << '\n';
		std::cout << "              CPU (1 thread) " << std::setw(8) << num / tc << " pat/s, GPU " << std::setw(8) << num / tg << " pat/s (includes first call overhead)\n";
		//allow for rare ties / degeneracies that legitimately resolve differently with rounding
		if(mismatch * 100 > num * nPh) ++failures;
	}
	std::cout << (failures ? "FAILED\n" : "passed\n");
	return failures ? 1 : 0;
}
