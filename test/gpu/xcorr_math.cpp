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
std::vector<Real> emulateGpuGrid(const size_t bw, std::complex<Real> const * flm, std::complex<Real> const * gln, const size_t nf) {
	const size_t slP = fft::fastSize((uint32_t)(2 * bw - 1));
	const size_t bwP = slP / 2 + 1;
	std::vector<Real> wig(bw * bw * bw);
	emsphinx::wigner::dTable<Real>(bw, wig.data(), true);

	gm::Cplx<Real> const * pF = (gm::Cplx<Real> const *)flm;
	gm::Cplx<Real> const * pG = (gm::Cplx<Real> const *)gln;

	//build FM table (per phase constant)
	std::vector< gm::Cplx<Real> > fm(bw * bw * bw);
	for(size_t k = 0; k < bw; k++) for(size_t m = 0; m < bw; m++) for(size_t j = 0; j < bw; j++) fm[(k * bw + m) * bw + j] = gm::fmValue(pF, wig.data(), bw, k, m, j);

	//GEMM + scatter
	fft::vector< std::complex<Real> > fxc(slP * slP * bwP, std::complex<Real>(0));
	gm::Cplx<Real>* pFxc = (gm::Cplx<Real>*)fxc.data();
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

	//separable inverse fft with the cuFFT plan parameters (emulated with fftw plan_many)
	std::vector<Real> xc(bwP * slP * slP);
	{
		int n2[2] = {(int)slP, (int)slP};
		int nb2[2] = {(int)slP, (int)slP};
		const int cols = (int)((bwP + nf - 1) / nf);
		fftw_plan p2 = fftw_plan_many_dft(2, n2, cols, (fftw_complex*)fxc.data(), nb2, (int)bwP, (int)nf, (fftw_complex*)fxc.data(), nb2, (int)bwP, (int)nf, FFTW_BACKWARD, FFTW_ESTIMATE);
		fftw_execute(p2);
		fftw_destroy_plan(p2);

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

int failures = 0;
void check(const bool ok, const std::string& msg) {
	if(!ok) {
		++failures;
		std::cout << "FAILED: " << msg << '\n';
	}
}

template <typename Real>
void runCase(const size_t bw, const bool mir, const size_t nf, std::mt19937_64& gen) {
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
	if(0 == failures) {
		std::cout << "all gpu math checks passed\n";
		return 0;
	}
	std::cout << failures << " gpu math checks failed\n";
	return 1;
}
