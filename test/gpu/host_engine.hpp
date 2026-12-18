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

//Host (CPU) implementation of the gpu::Engine interface, for tests without a GPU.
//It is built on the CPU correlators, with the same peak search semantics as the
//CUDA kernels, and is linked instead of the CUDA library (include it in exactly one
//translation unit).
//
//Mixed precision (makeDeviceData(..., low = true)) computes the cross correlation grid
//with the single precision CPU correlator (needs float FFTW, EM_USE_F); refinement stays
//in double. As in the CUDA mixed precision path, the wigner table of the grid is built in
//double precision and rounded once (built in single precision, the recursion overflows
//at high bandwidth: non finite values from bw ~150).

#ifndef _EMSPHINX_TEST_GPU_HOST_ENGINE_H_
#define _EMSPHINX_TEST_GPU_HOST_ENGINE_H_

#include <cmath>
#include <complex>
#include <memory>
#include <stdexcept>
#include <vector>

#include "sht/sht_xcorr.hpp"
#include "sht/wigner.hpp"
#include "gpu/xcorr_gpu.hpp"
#include "gpu/xcorr_math.hpp"

namespace emsphinx {
	namespace gpu {
		namespace hostemu {
			//expose the protected cross correlation grid
			template <typename T>
			struct GridCorr : public sphere::Correlator<T> {
				GridCorr(const size_t bw) : sphere::Correlator<T>(bw) {
					if(sizeof(T) < sizeof(double)) {//table in double, rounded once (like the GPU)
						std::vector<double> d(bw * bw * bw);
						wigner::dTable<double>(bw, d.data(), true);
						std::vector<T>& w = const_cast<std::vector<T>&>(this->xcLut->wigD);
						if(w.size() != d.size()) throw std::logic_error("unexpected wigner table size");
						std::copy(d.begin(), d.end(), w.begin());
					}
				}
				using sphere::Correlator<T>::compute;
				using sphere::Correlator<T>::xc;
			};

			//@brief: compute one (pattern, phase) grid in precision T and extract its peak
			template <typename T, typename R>
			void gridPeak(GridCorr<T>& grid, std::complex<T> const * flm, std::complex<T> const * gln, const bool mir, const size_t nf, std::vector<T> const * rDen, const size_t slP, Peak<R>& pk) {
				namespace gm = emsphinx::gpu::math;
				const size_t bwP = slP / 2 + 1;
				grid.compute(flm, gln, mir, nf, grid.xc.data());
				const auto& xc = grid.xc;
				auto val = [&](const size_t j) {return rDen ? xc[j] * (*rDen)[j] : xc[j];};
				T bv = -INFINITY;
				uint64_t bi = ~uint64_t(0);
				for(size_t j = 0; j < xc.size(); j++) if(gm::better(val(j), (uint64_t)j, bv, bi)) {bv = val(j); bi = j;}
				if(std::isnan(val(0)) || bi >= xc.size()) bi = 0;
				size_t nh[27];
				gm::neighborhood((size_t)bi, slP, bwP, nh);
				pk.idx = bi;
				for(size_t j = 0; j < 27; j++) pk.nh[j] = (R)val(nh[j]);
			}
		}

		template <typename R>
		struct DeviceData {
			Tables<R>                   tbl;
			std::vector< PhaseSpec<R> > phs;
			bool                        low = false;
		};

		template <typename R>
		std::shared_ptr< DeviceData<R> > makeDeviceData(const int, const Tables<R>& tbl, const std::vector< PhaseSpec<R> >& phases, const bool low) {
			std::shared_ptr< DeviceData<R> > d = std::make_shared< DeviceData<R> >();
			d->tbl = tbl;
			d->phs = phases;
			d->low = low && sizeof(R) > sizeof(float);
#ifndef EM_USE_F
			if(d->low) throw std::runtime_error("host emulation of mixed precision needs float FFTW (-DEMSPHINX_FFTW_F=ON)");
#endif
			return d;
		}

		template <typename R>
		struct Engine<R>::Impl {
			std::shared_ptr< DeviceData<R> >                               dd  ;
			size_t                                                         maxB;
			std::unique_ptr< hostemu::GridCorr<R> >                        grid;
			std::vector< std::unique_ptr< sphere::PhaseCorrelator<R> > >   cor ;
			std::vector< std::complex<R> >                                 spec;
#ifdef EM_USE_F
			std::unique_ptr< hostemu::GridCorr<float> >                    gridF;//mixed precision grid
			std::vector< std::vector< std::complex<float> > >              flmF ;
			std::vector< std::vector< float > >                            rDenF;
			std::vector< std::complex<float> >                             glnF ;
#endif
		};

		template <typename R>
		Engine<R>::Engine(std::shared_ptr< DeviceData<R> > data, size_t maxBatch, const size_t) : impl(new Impl()) {
			impl->dd   = data;
			impl->maxB = 0 == maxBatch ? 3 : maxBatch;//small batches to exercise sub batching
			const size_t bw = data->tbl.bw;
			impl->grid.reset(new hostemu::GridCorr<R>(bw));
			for(const PhaseSpec<R>& p : data->phs) {
				if(p.normalized) {
					impl->cor.emplace_back(new sphere::NormalizedCorrelator<R>(bw, p.flm.data(), p.flm2.data(), p.mirror, p.nFold, p.mlm.data()));
				} else {
					impl->cor.emplace_back(new sphere::UnNormalizedCorrelator<R>(bw, std::make_shared< std::vector< std::complex<R> > >(p.flm), p.mirror, p.nFold));
				}
			}
#ifdef EM_USE_F
			if(data->low) {
				impl->gridF.reset(new hostemu::GridCorr<float>(bw));
				for(const PhaseSpec<R>& p : data->phs) {
					impl->flmF .emplace_back(p.flm .begin(), p.flm .end());
					impl->rDenF.emplace_back(p.rDen.begin(), p.rDen.end());
				}
			}
#endif
		}
		template <typename R> Engine<R>::~Engine() {}
		template <typename R> size_t Engine<R>::maxBatch () const {return impl->maxB;}
		template <typename R> size_t Engine<R>::numPhases() const {return impl->dd->phs.size();}
		template <typename R> int    Engine<R>::device   () const {return 0;}
		template <typename R> size_t Engine<R>::cubeSize () const {return impl->dd->tbl.slP;}
		template <typename R> bool   Engine<R>::mixedPrecision() const {return impl->dd->low;}

		//same semantics as the CUDA correlate: (normalized) grid, arg max with serial scan tie breaking, neighborhood
		template <typename R>
		void Engine<R>::correlate(std::complex<R> const * gln, const size_t cnt, Peak<R> * pk) {
			if(cnt > impl->maxB) throw std::runtime_error("batch too large");
			const size_t bw  = impl->dd->tbl.bw;
			const size_t slP = impl->dd->tbl.slP;
			impl->spec.assign(gln, gln + cnt * bw * bw);
			const size_t nPh = impl->dd->phs.size();
			for(size_t i = 0; i < cnt; i++) {
#ifdef EM_USE_F
				if(impl->dd->low) impl->glnF.assign(gln + i * bw * bw, gln + (i + 1) * bw * bw);
#endif
				for(size_t p = 0; p < nPh; p++) {
					const PhaseSpec<R>& ph = impl->dd->phs[p];
#ifdef EM_USE_F
					if(impl->dd->low) {
						hostemu::gridPeak<float, R>(*impl->gridF, impl->flmF[p].data(), impl->glnF.data(), ph.mirror, ph.nFold, ph.normalized ? &impl->rDenF[p] : nullptr, slP, pk[i * nPh + p]);
						continue;
					}
#endif
					hostemu::gridPeak<R, R>(*impl->grid, ph.flm.data(), gln + i * bw * bw, ph.mirror, ph.nFold, ph.normalized ? &ph.rDen : nullptr, slP, pk[i * nPh + p]);
				}
			}
		}

		template <typename R>
		void Engine<R>::refine(RefineJob<R> * job, const size_t cnt, const R eps) {
			const size_t bw = impl->dd->tbl.bw;
			for(size_t i = 0; i < cnt; i++) job[i].corr = impl->cor[job[i].phase]->refinePeak(impl->spec.data() + job[i].pattern * bw * bw, job[i].eu, eps);
		}

		int deviceCount() {return 1;}
		std::string deviceDescription(const int) {return "host emulation";}
		bool available() {return true;}

		template class Engine<double>;
		template std::shared_ptr< DeviceData<double> > makeDeviceData<double>(const int, const Tables<double>&, const std::vector< PhaseSpec<double> >&, const bool);
	}
}

#endif//_EMSPHINX_TEST_GPU_HOST_ENGINE_H_
