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

#ifndef _EMSPHINX_GPU_XCORR_GPU_H_
#define _EMSPHINX_GPU_XCORR_GPU_H_

//Host side interface to the CUDA spherical cross correlation backend.
//This header has no CUDA dependencies so it can be included from regular C++
//translation units; the implementation lives in src/gpu/xcorr_gpu.cu.
//
//Pipeline for a batch of pattern spectra (see xcorr_gpu.cu for details):
//  1) per slice k: FFT of cross correlation is a pair of complex GEMMs (cuBLAS) between
//     a per phase table (flm * wigner d) and a per pattern table (gln * wigner d)
//  2) symmetric scatter into fftw style half complex layout
//  3) separable inverse 3D FFT (cuFFT) of the lower half of euler space
//  4) (normalization +) arg max + 3x3x3 neighborhood extraction
//  5) newton's method refinement of peaks (on the fly wigner d recursion)

#include <complex>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace emsphinx {

	namespace gpu {

		//@brief: coarse cross correlation peak returned by the GPU for a single (pattern, phase) pair
		template <typename Real>
		struct Peak {
			uint64_t idx   ;//vectorized index of maximum in the half euler cube (k * slP * slP + n * slP + m)
			Real     nh[27];//3x3x3 neighborhood (with glide plane periodic boundaries) around idx, [k][n][m] order
		};

		//@brief: a single newton's method refinement problem
		template <typename Real>
		struct RefineJob {
			uint32_t pattern;//index of pattern within the most recent batch passed to Engine::correlate / Engine::setSpectra
			uint32_t phase  ;//phase index
			Real     eu[3]  ;//input: initial ZYZ euler angles, output: refined ZYZ euler angles
			Real     corr   ;//output: (normalized) cross correlation at refined orientation
		};

		//@brief: description of a phase (reference master pattern) for the GPU
		template <typename Real>
		struct PhaseSpec {
			std::vector< std::complex<Real> > flm       ;//spherical harmonic coefficients of reference (bw * bw, \hat{f}^l_m at m * bw + l)
			std::vector< std::complex<Real> > flm2      ;//[normalized only] coefficients of reference^2
			std::vector< std::complex<Real> > mlm       ;//[normalized only] coefficients of detector window
			std::vector< Real               > rDen      ;//[normalized only] reciprocal of normalization over the euler grid (bwP * slP * slP)
			bool                              mirror    ;//equatorial mirror in reference
			size_t                            nFold     ;//rotational symmetry about z in reference
			bool                              normalized;//use normalized cross correlation
		};

		//@brief: wigner lookup tables and grid sizes (built on the host by buildTables in gpu/host.hpp)
		template <typename Real>
		struct Tables {
			size_t            bw ;//bandwidth
			size_t            slP;//side length of cross correlation cube (fft::fastSize(2 * bw - 1))
			std::vector<Real> wig;//d^j_{k,m}(pi/2) from wigner::dTable(bw, wig, true)
			std::vector<Real> pE ;//recursion tables from wigner::dTablePreBuild
			std::vector<Real> pW ;
			std::vector<Real> pB ;
		};

		//@brief: read only data for all phases resident on a single GPU (shared by all engines on that device)
		template <typename Real> struct DeviceData;

		//@brief       : upload phase data to a device
		//@param device: CUDA device ordinal
		//@param tbl   : wigner tables / grid sizes
		//@param phases: phases to index against
		//@param low   : mixed precision: compute the cross correlation grid (GEMMs, FFTs and peak search) in single
		//               precision, keep tables, spectra and refinement in Real (no effect when Real is float)
		//@return      : shared handle to device resident data
		template <typename Real>
		std::shared_ptr< DeviceData<Real> > makeDeviceData(const int device, const Tables<Real>& tbl, const std::vector< PhaseSpec<Real> >& phases, const bool low = false);

		//@brief: a batched GPU correlation engine (owns a CUDA stream and work space), not thread safe (use one per host thread at a time)
		template <typename Real>
		class Engine {
			public:
				//@brief         : construct an engine
				//@param data    : device resident phase data
				//@param maxBatch: maximum number of patterns per call to correlate (0 to choose automatically from available memory)
				//@param share   : number of engines that will share the device (used to split free memory when maxBatch == 0)
				Engine(std::shared_ptr< DeviceData<Real> > data, size_t maxBatch = 0, const size_t share = 1);
				~Engine();

				Engine(const Engine&) = delete;
				Engine& operator=(const Engine&) = delete;

				//@brief    : upload spectra and compute the coarse cross correlation peak for every (pattern, phase) pair
				//@param gln: pattern spectra (count * bw * bw values)
				//@param cnt: number of patterns (<= maxBatch())
				//@param pk : location to write peaks (cnt * numPhases() values, pk[pattern * numPhases() + phase])
				void correlate(std::complex<Real> const * gln, const size_t cnt, Peak<Real> * pk);

				//@brief    : refine orientations with newton's method (uses spectra from the most recent call to correlate)
				//@param job: refinement problems (updated in place)
				//@param cnt: number of problems
				//@param eps: convergence criterion in fractional grid pixels (same as Correlator::refinePeak)
				void refine(RefineJob<Real> * job, const size_t cnt, const Real eps = Real(0.01));

				//@brief : get the maximum batch size
				size_t maxBatch() const;

				//@brief : get the number of phases
				size_t numPhases() const;

				//@brief : get the CUDA device ordinal
				int device() const;

				//@brief : side length of the cross correlation grid
				size_t cubeSize() const;

				//@brief : is the cross correlation grid computed in single precision (with Real tables and refinement)
				bool mixedPrecision() const;

			private:
				struct Impl;
				std::unique_ptr<Impl> impl;
		};

		//@brief : get the number of visible CUDA devices (respects CUDA_VISIBLE_DEVICES)
		//@return: number of devices (0 if CUDA is unavailable)
		int deviceCount();

		//@brief       : get a human readable description of a device
		//@param device: CUDA device ordinal
		//@return      : description (name, memory, compute capability)
		std::string deviceDescription(const int device);

		//@brief   : was the library compiled with CUDA support
		bool available();

	}//gpu

}//emsphinx

#endif//_EMSPHINX_GPU_XCORR_GPU_H_
