/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                     *
 * Copyright (c) 2019-2019, De Graef Group, Carnegie Mellon University *
 * All rights reserved.                                                *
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
 * You should have received a copy of the GNU General Public License   *
 * along with this program; if not, check the Free Software Foundation *
 * website: <https://www.gnu.org/licenses/old-licenses/gpl-2.0.html>   *
 *                                                                     *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef _EMSPHINX_GPU_HOST_H_
#define _EMSPHINX_GPU_HOST_H_

#include <cstdint>
#include <cmath>
#include <algorithm>

#include "sht/sht_xcorr.hpp"
#include "sht/wigner.hpp"
#include "util/fft.hpp"
#include "gpu/xcorr_gpu.hpp"

namespace emsphinx {

	namespace gpu {

		//@brief   : build the wigner tables needed by the GPU backend (identical to those used by sphere::Correlator)
		//@param bw: bandwidth
		//@return  : tables
		template <typename Real>
		Tables<Real> buildTables(const size_t bw) {
			Tables<Real> t;
			t.bw  = bw;
			t.slP = (size_t)fft::fastSize((uint32_t)(2 * bw - 1));
			t.wig.assign(bw * bw * bw, Real(0));
			t.pE .assign(bw * bw     , Real(0));
			t.pW .assign(bw * bw * bw, Real(0));
			t.pB .assign(bw * bw * bw, Real(0));
			wigner::dTable        <Real>(bw, t.wig.data(), true);
			wigner::dTablePreBuild<Real>(bw, t.pE.data(), t.pW.data(), t.pB.data());
			return t;
		}

		//@brief    : sub pixel interpolate a peak from its neighborhood (identical to Correlator::interpPeak)
		//@param pk : coarse peak
		//@param slP: side length of cross correlation cube
		//@param eu : location to write ZYZ euler angles of peak
		//@return   : interpolated cross correlation
		template <typename Real>
		Real interpPeak(const Peak<Real>& pk, const size_t slP, Real * const eu) {
			size_t knm[3];
			sphere::detail::extractInds((size_t)pk.idx, slP, knm);

			Real xCorr[3][3][3];
			std::copy(pk.nh, pk.nh + 27, &xCorr[0][0][0]);

			Real x[3] = {0,0,0};
			Real peak0 = sphere::detail::interpolateMaxima(xCorr, x);
			const Real xMax = std::max(std::fabs(x[0]), std::max(std::fabs(x[1]), std::fabs(x[0])));//same as the CPU implementation
			if(xMax > Real(1)) {
				std::fill(x, x + 3, Real(0));
				peak0 = xCorr[1][1][1];
			}

			eu[0] = ((Real(knm[2]) + x[2])*4 - slP) * emsphinx::Constants<Real>::pi / (2 * slP);//alpha
			eu[1] = ((Real(knm[0]) + x[0])*2 - slP) * emsphinx::Constants<Real>::pi / (    slP);//beta
			eu[2] = ((Real(knm[1]) + x[1])*4 - slP) * emsphinx::Constants<Real>::pi / (2 * slP);//gamma
			return peak0;
		}

	}//gpu

}//emsphinx

#endif//_EMSPHINX_GPU_HOST_H_
