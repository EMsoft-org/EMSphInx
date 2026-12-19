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

//Validates the math used by the CUDA indexing backend against the reference CPU
//implementation WITHOUT requiring a GPU. The __host__ __device__ functions in
//gpu/xcorr_math.hpp are executed on the host here and every stage of the GPU
//pipeline is emulated with the same data layouts / FFT plan parameters that the
//CUDA implementation (src/gpu/xcorr_gpu.cu) uses:
//  1) GEMM formulation + scatter of the cross correlation spectra
//  2) separable inverse FFT with the cuFFT advanced layouts (emulated with FFTW plan_many)
//  3) 3x3x3 neighborhood extraction + sub pixel interpolation
//  4) on the fly wigner recursion for derivatives / hessian
//  5) newton's method refinement state machine

#include <iostream>
#include <random>
#include <vector>
#include <complex>
#include <algorithm>
#include <array>

#include "sht/sht_xcorr.hpp"
#include "sht/wigner.hpp"
#include "gpu/xcorr_math.hpp"
#include "gpu/host.hpp"

namespace gm = emsphinx::gpu::math;

//expose protected members of the reference correlator
template <typename Real>
struct RefCorr : public emsphinx::sphere::Correlator<Real> {
	typedef emsphinx::sphere::Correlator<Real> Base;
	RefCorr(const size_t bw) : Base(bw) {}
	using Base::compute;
	using Base::findPeak;
	using Base::xc;
	using Base::sl;
	using Base::slP;
	using Base::bwP;
};

template <typename Real>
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

template <typename Real>
Real maxAbs(Real const * a, const size_t n) {
	Real v = 0;
	for(size_t i = 0; i < n; i++) v = std::max(v, std::fabs(a[i]));
	return v;
}

//emulate the GPU computation of the (half) real space cross correlation grid
template <typename Real>
//@param xcPer: (compact only) also emulate the period grid of the CUDA kernels (gm::Period): spread of the orders
//              m = f * g into rows of L / 2 + 1, real FFTs of length L over the rows k < bwP
std::vector<Real> emulateGpuGrid(const size_t bw, std::complex<Real> const * flm, std::complex<Real> const * gln, const size_t nf, const bool mir = false, const bool compact = false, std::vector<Real>* xcPer = nullptr) {
	const size_t slP = fft::fastSize((uint32_t)(2 * bw - 1));
	const size_t bwP = slP / 2 + 1;
	std::vector<Real> wig(bw * bw * bw);
	emsphinx::wigner::dTable<Real>(bw, wig.data(), true);

	gm::Cplx<Real> const * pF = (gm::Cplx<Real> const *)flm;
	gm::Cplx<Real> const * pG = (gm::Cplx<Real> const *)gln;

	//GEMM + scatter
	fft::vector< std::complex<Real> > fxc(slP * slP * bwP, std::complex<Real>(0));
	gm::Cplx<Real>* pFxc = (gm::Cplx<Real>*)fxc.data();
	if(!compact) {
		//build FM table (per phase constant)
		std::vector< gm::Cplx<Real> > fm(bw * bw * bw);
		for(size_t k = 0; k < bw; k++) for(size_t m = 0; m < bw; m++) for(size_t j = 0; j < bw; j++) fm[(k * bw + m) * bw + j] = gm::fmValue(pF, wig.data(), bw, k, m, j);

		std::vector< gm::Cplx<Real> > gn(2 * bw * bw);
		for(size_t k = 0; k < bw; k++) {
			for(int s = 0; s < 2; s++) for(size_t n = 0; n < bw; n++) for(size_t j = 0; j < bw; j++) gn[(s * bw + n) * bw + j] = gm::gnValue(pG, wig.data(), bw, k, n, j, s);
			for(size_t n = 0; n < bw; n++) {
				for(size_t m = 0; m < bw; m++) {
					gm::Cplx<Real> v{0, 0}, vnc{0, 0};
					for(size_t j = k; j < bw; j++) {//GEMM with K = bw - k starting at j = k
						const gm::Cplx<Real> a = fm[(k * bw + m) * bw + j];
						const gm::Cplx<Real> b0 = gn[(0 * bw + n) * bw + j];
						const gm::Cplx<Real> b1 = gn[(1 * bw + n) * bw + j];
						const gm::Cplx<Real> p0 = gm::cmul(a, b0);
						const gm::Cplx<Real> p1 = gm::cmul(a, b1);
						v  .x += p0.x; v  .y += p0.y;
						vnc.x += p1.x; vnc.y += p1.y;
					}
					gm::scatterFxc(pFxc, slP, bwP, k, n, m, v, vnc);
				}
			}
		}

} else {
		//same layout as the CUDA kernels: compact tables per parity group, GEMMs over j >= k only, results scattered
		//into separate contiguous columns [col][k][n] (col = m / nf), 2D FFTs of the columns, then spread into fxc
		const gm::Compact cp(bw, nf, mir);
		const size_t cols = (bwP + nf - 1) / nf;
		fft::vector< std::complex<Real> > fcol(cols * slP * slP, std::complex<Real>(0));
		gm::Cplx<Real>* pCol = (gm::Cplx<Real>*)fcol.data();
		for(size_t q = 0; q < cp.groups(); q++) {
			const size_t nm = cp.rows(q), nj = cp.cols(q);
			if(0 == nm || 0 == nj) continue;
			std::vector< gm::Cplx<Real> > fmc(bw * nm * nj), gnc(2 * bw * nj);
			for(size_t k = 0; k < bw; k++) for(size_t i = 0; i < nm; i++) for(size_t t = 0; t < nj; t++) fmc[(k * nm + i) * nj + t] = gm::fmValue(pF, wig.data(), bw, k, cp.mOf(q, i), cp.jOf(q, t));
			for(size_t k = 0; k < bw; k++) {
				for(int s = 0; s < 2; s++) for(size_t n = 0; n < bw; n++) for(size_t t = 0; t < nj; t++) gnc[(s * bw + n) * nj + t] = gm::gnValue(pG, wig.data(), bw, k, n, cp.jOf(q, t), s);
				const size_t t0 = cp.tStart(q, k);
				for(size_t n = 0; n < bw; n++) {
					for(size_t i = 0; i < nm; i++) {
						gm::Cplx<Real> v{0, 0}, vnc{0, 0};
						for(size_t t = t0; t < nj; t++) {//GEMM with K = nj - t0
							const gm::Cplx<Real> a  = fmc[(k * nm + i) * nj + t];
							const gm::Cplx<Real> p0 = gm::cmul(a, gnc[(0 * bw + n) * nj + t]);
							const gm::Cplx<Real> p1 = gm::cmul(a, gnc[(1 * bw + n) * nj + t]);
							v  .x += p0.x; v  .y += p0.y;
							vnc.x += p1.x; vnc.y += p1.y;
						}
						const size_t m = cp.mOf(q, i);
						gm::scatterCol(pCol + (m / nf) * slP * slP, slP, k, n, m, v, vnc);
					}
				}
			}
		}
		int n2[2] = {(int)slP, (int)slP};
		fftw_plan p2 = fftw_plan_many_dft(2, n2, (int)cols, (fftw_complex*)fcol.data(), NULL, 1, (int)(slP * slP), (fftw_complex*)fcol.data(), NULL, 1, (int)(slP * slP), FFTW_BACKWARD, FFTW_ESTIMATE);
		fftw_execute(p2);
		fftw_destroy_plan(p2);
		if(xcPer) {//period grid (spread kernel with g, then real FFTs of length L)
			const gm::Period pr(slP, nf);
			fft::vector< std::complex<Real> > fr(pr.rows() * pr.LP);
			for(size_t row = 0; row < pr.rows(); row++) {
				for(size_t f = 0; f < pr.LP; f++) {
					const size_t m = f * pr.g;
					fr[row * pr.LP + f] = (m % nf == 0) ? fcol[(m / nf) * slP * slP + row] : std::complex<Real>(0);
				}
			}
			int n1[1] = {(int)pr.L};
			int ib[1] = {(int)pr.LP};
			int ob[1] = {(int)pr.L};
			fft::vector<Real> out(pr.len());
			fftw_plan p1 = fftw_plan_many_dft_c2r(1, n1, (int)pr.rows(), (fftw_complex*)fr.data(), ib, 1, (int)pr.LP, out.data(), ob, 1, (int)pr.L, FFTW_ESTIMATE);
			fftw_execute(p1);
			fftw_destroy_plan(p1);
			xcPer->assign(out.begin(), out.end());
		}
		for(size_t row = 0; row < slP * slP; row++) for(size_t m = 0; m < bwP; m++) fxc[row * bwP + m] = (m % nf == 0) ? fcol[(m / nf) * slP * slP + row] : std::complex<Real>(0);//spread kernel
	}

	//separable inverse fft with the cuFFT plan parameters (emulated with fftw plan_many)
	std::vector<Real> xc(bwP * slP * slP);
	{
		int n2[2] = {(int)slP, (int)slP};
		int nb2[2] = {(int)slP, (int)slP};
		const int cols = (int)((bwP + nf - 1) / nf);
		if(!compact) {
		fftw_plan p2 = fftw_plan_many_dft(2, n2, cols, (fftw_complex*)fxc.data(), nb2, (int)bwP, (int)nf, (fftw_complex*)fxc.data(), nb2, (int)bwP, (int)nf, FFTW_BACKWARD, FFTW_ESTIMATE);
		fftw_execute(p2);
		fftw_destroy_plan(p2);
		}

		int n1[1] = {(int)slP};
		int ib[1] = {(int)bwP};
		int ob[1] = {(int)slP};
		fft::vector<Real> out(bwP * slP * slP);
		fftw_plan p1 = fftw_plan_many_dft_c2r(1, n1, (int)(bwP * slP), (fftw_complex*)fxc.data(), ib, 1, (int)bwP, out.data(), ob, 1, (int)slP, FFTW_ESTIMATE);
		fftw_execute(p1);
		fftw_destroy_plan(p1);
		std::copy(out.begin(), out.end(), xc.begin());
	}
	return xc;
}

template <typename Real>
gm::EvalCtx<Real> makeCtx(Real const * eu, const size_t bw, const size_t nf, const bool mir, const bool der, std::vector<Real> const & pE, std::vector<Real> const & pW, std::vector<Real> const & pB) {
	gm::EvalCtx<Real> c;
	c.init(eu, (int)bw, (int)nf, mir, der, pE.data(), pW.data(), pB.data());
	return c;
}

template <typename Real>
void emulateEval(Real const * eu, const size_t bw, const size_t nf, const bool mir, const bool der, std::complex<Real> const * flm, std::complex<Real> const * gln, std::vector<Real> const & pE, std::vector<Real> const & pW, std::vector<Real> const & pB, Real wrk[10]) {
	gm::EvalCtx<Real> c = makeCtx(eu, bw, nf, mir, der, pE, pW, pB);
	std::fill(wrk, wrk + 10, Real(0));
	for(int q = 0; q < c.numPairs(); q++) gm::accumulatePair(c, q, (gm::Cplx<Real> const*)flm, (gm::Cplx<Real> const*)gln, wrk);
}

//@brief: emulateEval as the GPU runs it: tables in the symmetric layout and the loops over j of each warp (32
//        consecutive pairs, or the 'warp' pairs given) aligned to the warp's smallest start
template <typename Real>
void emulateEvalWarp(Real const * eu, const size_t bw, const size_t nf, const bool mir, const bool der, std::complex<Real> const * flm, std::complex<Real> const * gln, std::vector<Real> const & pE, std::vector<Real> const & pWs, std::vector<Real> const & pBs, Real wrk[10], const int warp = 32) {
	gm::EvalCtx<Real> c;
	c.init(eu, (int)bw, (int)nf, mir, der, pE.data(), pWs.data(), pBs.data(), true);
	std::fill(wrk, wrk + 10, Real(0));
	const int np = c.numPairs();
	for(int q = 0; q < np; q++) {
		const int w0 = q / warp * warp;
		int jA = (int)bw;
		for(int i = w0; i < std::min(np, w0 + warp); i++) jA = std::min(jA, c.pairStart(i));
		gm::accumulatePair(c, q, (gm::Cplx<Real> const*)flm, (gm::Cplx<Real> const*)gln, wrk, jA);
	}
}

int failures = 0;
void check(const bool ok, const std::string& msg) {
	if(!ok) {
		++failures;
		std::cout << "FAILED: " << msg << '\n';
	}
}

template <typename Real>
void runCase(const size_t bw, const bool mir, const size_t nf, std::mt19937_64& gen, const bool gridOnly = false) {
	std::cout << "bw = " << bw << ", mirror = " << mir << ", nFold = " << nf << '\n';
	std::vector< std::complex<Real> > flm = randomHarmonics<Real>(bw, mir, nf, gen);

	//rotate reference to build a pattern with a known orientation
	std::uniform_real_distribution<Real> uDist(-1, 1);
	Real euTrue[3] = {uDist(gen) * 3, std::fabs(uDist(gen)) * 2 + Real(0.3), uDist(gen) * 3};
	std::vector< std::complex<Real> > gln(bw * bw);
	emsphinx::wigner::rotateHarmonics(bw, flm.data(), gln.data(), euTrue);
	std::vector< std::complex<Real> > noise = randomHarmonics<Real>(bw, false, 1, gen);
	for(size_t i = 0; i < gln.size(); i++) gln[i] += noise[i] * Real(0.05);

	RefCorr<Real> ref(bw);
	const size_t slP = ref.slP;
	const size_t bwP = ref.bwP;

	//1+2) correlation grid
	ref.compute(flm.data(), gln.data(), mir, nf, ref.xc.data());
	std::vector<Real> xcGpu = emulateGpuGrid<Real>(bw, flm.data(), gln.data(), nf);
	{
		Real maxDif = 0;
		for(size_t i = 0; i < xcGpu.size(); i++) maxDif = std::max(maxDif, std::fabs(xcGpu[i] - ref.xc[i]));
		const Real rel = maxDif / maxAbs(ref.xc.data(), ref.xc.size());
		std::cout << "\tgrid      rel err: " << rel << '\n';
		check(rel < 1e-12, "cross correlation grid");
	}
	{//GEMMs restricted to the non zero rows / terms (the layout of the CUDA kernels)
		std::vector<Real> xcPer;
		std::vector<Real> xcC = emulateGpuGrid<Real>(bw, flm.data(), gln.data(), nf, mir, true, &xcPer);
		Real maxDif = 0;
		for(size_t i = 0; i < xcC.size(); i++) maxDif = std::max(maxDif, std::fabs(xcC[i] - ref.xc[i]));
		const Real rel = maxDif / maxAbs(ref.xc.data(), ref.xc.size());
		std::cout << "\tcompact   rel err: " << rel << '\n';
		check(rel < 1e-12, "cross correlation grid (compact GEMMs)");
		const gm::Compact cp(bw, nf, mir);
		size_t m = 0, t = 0;
		for(size_t q = 0; q < cp.groups(); q++) {m += cp.rows(q); t += cp.rows(q) * cp.cols(q);}
		std::cout << "\tcompact   rows " << m << " of " << bw << ", GEMM size " << t << " of " << bw * bw << '\n';

		//period grid: every full grid value is in the period grid, the peak and its neighborhood are the same
		const gm::Period pr(slP, nf);
		const Real scl = maxAbs(ref.xc.data(), ref.xc.size());
		Real perDif = 0;
		for(size_t i = 0; i < pr.fullLen(); i++) perDif = std::max(perDif, std::fabs(xcPer[pr.reduced(i)] - ref.xc[i]));
		for(size_t i = 0; i < pr.len(); i++) if(pr.reduced(pr.full(i)) != i) perDif = INFINITY;
		std::cout << "\tperiod    L = " << pr.L << " of " << slP << ", rel err: " << perDif / scl << '\n';
		check(perDif / scl < 1e-12, "period grid");

		size_t iPer = 0;
		Real   vPer = -INFINITY;
		for(size_t i = 0; i < xcPer.size(); i++) if(gm::better(xcPer[i], (uint64_t)i, vPer, (uint64_t)iPer)) {vPer = xcPer[i]; iPer = i;}
		const size_t iFull = pr.full(iPer);
		check(std::fabs(ref.xc[iFull] - *std::max_element(ref.xc.begin(), ref.xc.end())) / scl < 1e-12, "period grid peak");
		std::mt19937_64 genP(4321);//own generator: drawing from gen would change the random data of the later cases
		std::uniform_int_distribution<size_t> iDist(0, pr.fullLen() - 1);
		std::vector<size_t> tests = {0, iFull, pr.fullLen() - 1, (bwP - 1) * slP * slP, (bwP - 1) * slP * slP + slP - 1, (bwP - 1) * slP * slP + bwP - 1};
		for(int i = 0; i < 300; i++) tests.push_back(iDist(genP));
		Real nhDif = 0;
		for(const size_t idx : tests) {
			size_t nh[27];
			gm::neighborhood(idx, slP, bwP, nh);
			for(size_t j = 0; j < 27; j++) if(nh[j] < pr.fullLen()) nhDif = std::max(nhDif, std::fabs(xcPer[pr.reduced(nh[j])] - ref.xc[nh[j]]));
		}
		check(nhDif / scl < 1e-12, "period grid neighborhood");
	}
	if(gridOnly) return;//symmetric references can have exactly tied peaks, decided by rounding

	//3) peak + neighborhood + interpolation
	{
		const size_t iRef = ref.findPeak();
		size_t iGpu = 0;
		Real   vGpu = -INFINITY;
		for(size_t i = 0; i < xcGpu.size(); i++) if(gm::better(xcGpu[i], (uint64_t)i, vGpu, (uint64_t)iGpu)) {vGpu = xcGpu[i]; iGpu = i;}
		check(iRef == iGpu, "peak index");

		//neighborhood indices for many points (including faces / glide plane)
		std::uniform_int_distribution<size_t> iDist(0, bwP * slP * slP - 1);
		std::vector<size_t> tests = {0, iRef, bwP * slP * slP - 1, (bwP - 1) * slP * slP, (bwP - 1) * slP * slP + slP - 1};
		for(int i = 0; i < 200; i++) tests.push_back(iDist(gen));
		size_t bad = 0;
		for(const size_t idx : tests) {
			Real nhRef[3][3][3];
			ref.template extractNeighborhood<1>(idx, nhRef);
			size_t nh[27];
			gm::neighborhood(idx, slP, bwP, nh);
			for(size_t j = 0; j < 27; j++) if(ref.xc[nh[j]] != (&nhRef[0][0][0])[j]) ++bad;
		}
		check(0 == bad, "neighborhood extraction");

		emsphinx::gpu::Peak<Real> pk;
		pk.idx = iGpu;
		size_t nh[27];
		gm::neighborhood(iGpu, slP, bwP, nh);
		for(size_t j = 0; j < 27; j++) pk.nh[j] = xcGpu[nh[j]];
		Real euRef[3], euGpu[3];
		const Real pRef = ref.interpPeak(iRef, euRef);
		const Real pGpu = emsphinx::gpu::interpPeak(pk, slP, euGpu);
		Real d = std::fabs(pRef - pGpu) / std::fabs(pRef);
		for(int i = 0; i < 3; i++) d = std::max(d, std::fabs(euRef[i] - euGpu[i]));
		std::cout << "\tinterp        err: " << d << '\n';
		check(d < 1e-9, "sub pixel interpolation");
	}

	//4) derivatives
	std::vector<Real> pE(bw * bw), pW(bw * bw * bw), pB(bw * bw * bw);
	emsphinx::wigner::dTablePreBuild<Real>(bw, pE.data(), pW.data(), pB.data());
	{
		std::vector< std::array<Real, 3> > eus = {
			{euTrue[0], euTrue[1], euTrue[2]},
			{Real(0.1), Real(-0.7), Real(2.0)},
			{Real(-2.5), Real(2.9), Real(0.4)},
			{Real(1.0), Real(5.5), Real(-1.0)},//beta > pi
			{Real(0.3), Real(-4.0), Real(0.2)},//beta < -pi
			{Real(0.3), Real(1.5707963267948966), Real(0.2)},//beta = pi/2
		};
		for(int i = 0; i < 20; i++) eus.push_back({uDist(gen) * 4, uDist(gen) * 4, uDist(gen) * 4});
		Real worst = 0;
		for(const auto& e : eus) {
			Real jac[3], hes[9], jac2[3], hes2[9], wrk[10];
			const Real cRef = ref.derivatives(flm.data(), gln.data(), e.data(), jac, hes, bw, mir, nf, true);
			emulateEval<Real>(e.data(), bw, nf, mir, true, flm.data(), gln.data(), pE, pW, pB, wrk);
			gm::unpack(wrk, jac2, hes2);
			Real scl = std::fabs(cRef);
			for(int j = 0; j < 3; j++) scl = std::max(scl, std::fabs(jac[j]));
			for(int j = 0; j < 9; j++) scl = std::max(scl, std::fabs(hes[j]));
			Real d = std::fabs(cRef - wrk[0]);
			for(int j = 0; j < 3; j++) d = std::max(d, std::fabs(jac[j] - jac2[j]));
			for(int j = 0; j < 9; j++) d = std::max(d, std::fabs(hes[j] - hes2[j]));
			worst = std::max(worst, d / scl);

			const Real cRef0 = ref.derivatives(flm.data(), gln.data(), e.data(), NULL, NULL, bw, mir, nf, false);
			emulateEval<Real>(e.data(), bw, nf, mir, false, flm.data(), gln.data(), pE, pW, pB, wrk);
			worst = std::max(worst, std::fabs(cRef0 - wrk[0]) / std::max(std::fabs(cRef0), scl));
		}
		std::cout << "\tderiv     rel err: " << worst << '\n';
		check(worst < 1e-10, "derivatives");

		//the GPU's table layout and warp aligned loops do exactly the same arithmetic: results must be bit identical
		std::vector<Real> pWs(pW.size()), pBs(pB.size());
		gm::symWigTable(bw, pW.data(), pWs.data());
		gm::symWigTable(bw, pB.data(), pBs.data());
		size_t diff = 0;
		for(const auto& e : eus) {
			for(const bool der : {true, false}) {
				for(const int warp : {32, 7, 1}) {
					Real w0[10], w1[10];
					emulateEval    <Real>(e.data(), bw, nf, mir, der, flm.data(), gln.data(), pE, pW , pB , w0);
					emulateEvalWarp<Real>(e.data(), bw, nf, mir, der, flm.data(), gln.data(), pE, pWs, pBs, w1, warp);
					for(int j = 0; j < 10; j++) if(w0[j] != w1[j]) ++diff;
				}
			}
		}
		std::cout << "\tGPU layout    differing values: " << diff << '\n';
		check(0 == diff, "refinement with symmetric tables and warp aligned loops");
	}

	//5) newton refinement from the interpolated peak and from perturbed starts
	{
		Real eu0[3];
		const size_t iRef = ref.findPeak();
		ref.interpPeak(iRef, eu0);
		std::vector< std::array<Real, 3> > starts = {{eu0[0], eu0[1], eu0[2]}};
		std::normal_distribution<Real> nDist(0, Real(0.02));
		for(int i = 0; i < 6; i++) starts.push_back({eu0[0] + nDist(gen), eu0[1] + nDist(gen), eu0[2] + nDist(gen)});
		starts.push_back({Real(0.2), Real(0), Real(0.1)});//degenerate beta
		Real worst = 0;
		for(const auto& s : starts) {
			Real euRef[3] = {s[0], s[1], s[2]};
			const Real cRef = ref.refinePeak(flm.data(), gln.data(), mir, nf, euRef);

			gm::NewtonState<Real> st;
			st.init(s.data(), slP);
			Real wrk[10];
			while(gm::Active == st.status) {
				emulateEval<Real>(st.eu, bw, nf, mir, true, flm.data(), gln.data(), pE, pW, pB, wrk);
				st.update(wrk, slP, Real(0.01));
			}
			Real cGpu = st.peak;
			if(gm::Failed == st.status) {
				std::copy(st.eu0, st.eu0 + 3, st.eu);
				emulateEval<Real>(st.eu, bw, nf, mir, false, flm.data(), gln.data(), pE, pW, pB, wrk);
				cGpu = wrk[0];
			}
			Real d = std::fabs(cRef - cGpu) / std::fabs(cRef);
			for(int i = 0; i < 3; i++) d = std::max(d, std::fabs(euRef[i] - st.eu[i]));
			worst = std::max(worst, d);
		}
		std::cout << "\tnewton        err: " << worst << '\n';
		check(worst < 1e-8, "newton refinement");
	}
}

int main() {
	std::mt19937_64 gen(1234);
	const size_t bws[] = {15, 16, 31, 44};
	for(const size_t bw : bws) {
		runCase<double>(bw, false, 1, gen);
		runCase<double>(bw, true , 1, gen);
		runCase<double>(bw, true , 4, gen);
		runCase<double>(bw, false, 3, gen);
		runCase<double>(bw, true , 6, gen);
	}
	std::mt19937_64 gen2(5678);//odd and 2 fold symmetry with a mirror (both parity groups of the compact GEMMs)
	for(const size_t bw : bws) {
		runCase<double>(bw, true , 3, gen2, true);
		runCase<double>(bw, true , 2, gen2, true);
	}
	if(0 == failures) {
		std::cout << "all gpu math checks passed\n";
		return 0;
	}
	std::cout << failures << " gpu math checks failed\n";
	return 1;
}
