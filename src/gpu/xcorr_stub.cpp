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

//fallback implementation of the GPU interface for builds without CUDA (EMSPHINX_BUILD_CUDA=OFF)

#include <stdexcept>

#include "gpu/xcorr_gpu.hpp"

namespace emsphinx {

	namespace gpu {

		template <typename Real> struct DeviceData {};
		template <typename Real> struct Engine<Real>::Impl {};

		namespace {
			[[noreturn]] void unavailable() {throw std::runtime_error("EMSphInx was built without CUDA support (reconfigure with -DEMSPHINX_BUILD_CUDA=ON)");}
		}

		template <typename Real>
		std::shared_ptr< DeviceData<Real> > makeDeviceData(const int, const Tables<Real>&, const std::vector< PhaseSpec<Real> >&, const bool) {unavailable();}

		template <typename Real> Engine<Real>::Engine(std::shared_ptr< DeviceData<Real> >, size_t, const size_t) {unavailable();}
		template <typename Real> Engine<Real>::~Engine() {}
		template <typename Real> void   Engine<Real>::correlate(std::complex<Real> const *, const size_t, Peak<Real> *) {unavailable();}
		template <typename Real> void   Engine<Real>::refine   (RefineJob<Real> *, const size_t, const Real)         {unavailable();}
		template <typename Real> size_t Engine<Real>::maxBatch () const {return 0;}
		template <typename Real> size_t Engine<Real>::numPhases() const {return 0;}
		template <typename Real> int    Engine<Real>::device   () const {return -1;}
		template <typename Real> size_t Engine<Real>::cubeSize () const {return 0;}
		template <typename Real> bool   Engine<Real>::mixedPrecision() const {return false;}

		int deviceCount() {return 0;}
		std::string deviceDescription(const int) {return "CUDA support not compiled";}
		bool available() {return false;}

		template class Engine<float >;
		template class Engine<double>;
		template std::shared_ptr< DeviceData<float > > makeDeviceData<float >(const int, const Tables<float >&, const std::vector< PhaseSpec<float > >&, const bool);
		template std::shared_ptr< DeviceData<double> > makeDeviceData<double>(const int, const Tables<double>&, const std::vector< PhaseSpec<double> >&, const bool);

	}//gpu

}//emsphinx
