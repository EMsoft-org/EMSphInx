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

//CUDA implementation of batched spherical cross correlation + peak refinement
//
//Notation (identical to sht/sht_xcorr.hpp):
//  bw : bandwidth (harmonics j < bw)
//  slP: (zero padded) side length of the euler angle cross correlation grid
//  bwP: slP / 2 + 1, number of halfcomplex values along the fastest FFT dimension
//       and the number of slices of the real space grid that are kept
//
//The per element math is in include/gpu/xcorr_math.hpp and is validated against
//the CPU implementation by test/gpu/xcorr_math.cpp (which runs without a GPU).

#include <algorithm>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cufft.h>
#include <string>

#include "gpu/xcorr_gpu.hpp"
#include "gpu/xcorr_math.hpp"

#include <math_constants.h>

namespace emsphinx {

	namespace gpu {

		namespace {

			namespace gm = math;

			////////////////////////////////////////////////////////////////////////
			//                          error handling                            //
			////////////////////////////////////////////////////////////////////////

			void check(const cudaError_t err, char const * what) {
				if(cudaSuccess != err) {
					std::stringstream ss;
					ss << "CUDA error during " << what << ": " << cudaGetErrorString(err);
					throw std::runtime_error(ss.str());
				}
			}

			void check(const cublasStatus_t err, char const * what) {
				if(CUBLAS_STATUS_SUCCESS != err) {
					std::stringstream ss;
					ss << "cuBLAS error " << (int)err << " during " << what;
					throw std::runtime_error(ss.str());
				}
			}

			void check(const cufftResult err, char const * what) {
				if(CUFFT_SUCCESS != err) {
					std::stringstream ss;
					ss << "cuFFT error " << (int)err << " during " << what;
					throw std::runtime_error(ss.str());
				}
			}

			//@brief: RAII device allocation
			template <typename T>
			struct DevBuf {
				T*     ptr = nullptr;
				size_t num = 0;
				DevBuf() = default;
				DevBuf(const DevBuf&) = delete;
				DevBuf& operator=(const DevBuf&) = delete;
				~DevBuf() {if(ptr) cudaFree(ptr);}
				void resize(const size_t n) {
					if(n <= num) return;
					if(ptr) {cudaFree(ptr); ptr = nullptr; num = 0;}
					check(cudaMalloc((void**)&ptr, std::max<size_t>(n, 1) * sizeof(T)), "device allocation");
					num = n;
				}
				void upload(T const * src, const size_t n, cudaStream_t s = 0) {
					resize(n);
					if(n) check(cudaMemcpyAsync(ptr, src, n * sizeof(T), cudaMemcpyHostToDevice, s), "host to device copy");
				}
			};

			//@brief: RAII pinned host allocation
			template <typename T>
			struct HostBuf {
				T*     ptr = nullptr;
				size_t num = 0;
				HostBuf() = default;
				HostBuf(const HostBuf&) = delete;
				HostBuf& operator=(const HostBuf&) = delete;
				~HostBuf() {if(ptr) cudaFreeHost(ptr);}
				void resize(const size_t n) {
					if(n <= num) return;
					if(ptr) {cudaFreeHost(ptr); ptr = nullptr; num = 0;}
					check(cudaMallocHost((void**)&ptr, std::max<size_t>(n, 1) * sizeof(T)), "pinned allocation");
					num = n;
				}
			};

			//@brief: scope guard to select a device
			struct DeviceScope {
				int prev;
				DeviceScope(const int dev) {
					check(cudaGetDevice(&prev), "cudaGetDevice");
					if(prev != dev) check(cudaSetDevice(dev), "cudaSetDevice");
				}
				~DeviceScope() {cudaSetDevice(prev);}
			};

			////////////////////////////////////////////////////////////////////////
			//                     type dispatch for libraries                    //
			////////////////////////////////////////////////////////////////////////

			template <typename Real> struct Lib;

			template <> struct Lib<double> {
				typedef cuDoubleComplex BlasCplx;
				static const cufftType c2c = CUFFT_Z2Z;
				static const cufftType c2r = CUFFT_Z2D;
				static cublasStatus_t gemm(cublasHandle_t h, cublasOperation_t ta, cublasOperation_t tb, int m, int n, int k, gm::Cplx<double> const * a, int lda, gm::Cplx<double> const * b, int ldb, gm::Cplx<double> * c, int ldc) {
					const cuDoubleComplex one  = make_cuDoubleComplex(1, 0);
					const cuDoubleComplex zero = make_cuDoubleComplex(0, 0);
					return cublasZgemm(h, ta, tb, m, n, k, &one, (cuDoubleComplex const*)a, lda, (cuDoubleComplex const*)b, ldb, &zero, (cuDoubleComplex*)c, ldc);
				}
				static cufftResult execC2C(cufftHandle p, gm::Cplx<double>* io) {return cufftExecZ2Z(p, (cufftDoubleComplex*)io, (cufftDoubleComplex*)io, CUFFT_INVERSE);}
				static cufftResult execC2R(cufftHandle p, gm::Cplx<double>* in, double* out) {return cufftExecZ2D(p, (cufftDoubleComplex*)in, out);}
			};

			template <> struct Lib<float> {
				typedef cuComplex BlasCplx;
				static const cufftType c2c = CUFFT_C2C;
				static const cufftType c2r = CUFFT_C2R;
				static cublasStatus_t gemm(cublasHandle_t h, cublasOperation_t ta, cublasOperation_t tb, int m, int n, int k, gm::Cplx<float> const * a, int lda, gm::Cplx<float> const * b, int ldb, gm::Cplx<float> * c, int ldc) {
					const cuComplex one  = make_cuComplex(1, 0);
					const cuComplex zero = make_cuComplex(0, 0);
					return cublasCgemm(h, ta, tb, m, n, k, &one, (cuComplex const*)a, lda, (cuComplex const*)b, ldb, &zero, (cuComplex*)c, ldc);
				}
				static cufftResult execC2C(cufftHandle p, gm::Cplx<float>* io) {return cufftExecC2C(p, (cufftComplex*)io, (cufftComplex*)io, CUFFT_INVERSE);}
				static cufftResult execC2R(cufftHandle p, gm::Cplx<float>* in, float* out) {return cufftExecC2R(p, (cufftComplex*)in, out);}
			};

			template <typename Real> __device__ Real negInf();
			template <> __device__ double negInf<double>() {return -CUDART_INF;}
			template <> __device__ float  negInf<float >() {return -CUDART_INF_F;}

			unsigned int gridFor(const size_t n, const unsigned int block) {
				return (unsigned int) std::min<size_t>((n + block - 1) / block, 65535u * 64u);
			}

			////////////////////////////////////////////////////////////////////////
			//                               kernels                              //
			////////////////////////////////////////////////////////////////////////

			//The GEMMs only cover the rows and terms that can be non zero (gm::Compact): rows m % nf == 0 of the
			//reference, and with a mirror only the terms j with the parity of m (parity group q of the rows).

			//@brief: build the compact FM table of parity group q: FM[k][i][t] = flm[m][j] * d^j_{k,m}(pi/2), m = mOf(q, i), j = jOf(q, t)
			template <typename Real>
			__global__ void buildFmKernel(gm::Cplx<Real> const * flm, Real const * wig, const gm::Compact cp, const size_t q, gm::Cplx<Real> * fm) {
				const size_t nm = cp.rows(q), nj = cp.cols(q);
				const size_t total = cp.bw * nm * nj;
				for(size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < total; i += (size_t)gridDim.x * blockDim.x) {
					const size_t t = i % nj;
					const size_t r = (i / nj) % nm;
					const size_t k = i / (nj * nm);
					fm[i] = gm::fmValue(flm, wig, cp.bw, k, cp.mOf(q, r), cp.jOf(q, t));
				}
			}

			//@brief: build GN[kk][p][s][n][t] (j = jOf(q, t)) for slices k0 <= k < k0 + kn
			template <typename Real>
			__global__ void buildGnKernel(gm::Cplx<Real> const * gln, Real const * wig, const gm::Compact cp, const size_t q, const size_t k0, const size_t kn, const size_t np, gm::Cplx<Real> * gn) {
				const size_t bw = cp.bw, nj = cp.cols(q);
				const size_t total = kn * np * 2 * bw * nj;
				for(size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < total; i += (size_t)gridDim.x * blockDim.x) {
					const size_t t  = i % nj;
					const size_t n  = (i / nj) % bw;
					const size_t s  = (i / (nj * bw)) % 2;
					const size_t p  = (i / (nj * bw * 2)) % np;
					const size_t kk =  i / (nj * bw * 2 * np);
					gn[i] = gm::gnValue(gln + p * bw * bw, wig, bw, k0 + kk, n, cp.jOf(q, t), (int)s);
				}
			}

			//@brief: scatter the GEMM results of parity group q for slices k0 <= k < k0 + kn into the columns of the
			//        FFT of the cross correlation: fcol[p][m / nf][k][n] (cols columns per pattern, see spreadKernel)
			//@note : n is the fastest index so that neighboring threads write neighboring elements of a column
			template <typename Real>
			__global__ void scatterKernel(gm::Cplx<Real> const * c, const gm::Compact cp, const size_t q, const size_t k0, const size_t kn, const size_t np, const size_t slP, const size_t cols, gm::Cplx<Real> * fcol) {
				const size_t bw    = cp.bw, nm = cp.rows(q);
				const size_t total = kn * np * nm * bw;
				const size_t rows  = np * 2 * bw;
				const size_t area  = slP * slP;
				for(size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < total; i += (size_t)gridDim.x * blockDim.x) {
					const size_t n  = i % bw;
					const size_t r  = (i / bw) % nm;
					const size_t p  = (i / (bw * nm)) % np;
					const size_t kk =  i / (bw * nm * np);
					gm::Cplx<Real> const * pc = c + kk * rows * nm;
					const gm::Cplx<Real> v    = pc[((p * 2 + 0) * bw + n) * nm + r];
					const gm::Cplx<Real> vncU = pc[((p * 2 + 1) * bw + n) * nm + r];
					const size_t m = cp.mOf(q, r);
					gm::scatterCol(fcol + (p * cols + m / cp.nf) * area, slP, k0 + kk, n, m, v, vncU);
				}
			}

			//@brief: spread the (2D transformed) columns into the rows of the real FFT of one period along m (gm::Period):
			//        fxc[p][k][n][f] = fcol[p][m / nf][k][n] for the order m = f * g if m % nf == 0, zero otherwise, for the
			//        rows k < bwP that the real FFTs transform (f in [0, LP), LP = L / 2 + 1 orders per row)
			//@note : writes every element it covers (no separate zeroing). A block handles RB consecutive rows (k, n): it first
			//        reads the non zero columns of those rows into shared memory (cols x RB values), then each row is written
			//        by a warp, f fastest so that the writes are contiguous. Launch with blockDim (32, RB) and
			//        cols * RB * sizeof(Cplx<Real>) bytes of dynamic shared memory. The index math per written element is a
			//        few 32 bit additions: integer division (64 bit in particular) is slow on the GPU and made a one element
			//        per thread version of this kernel compute bound.
			template <typename Real, unsigned int RB>
			__global__ void spreadKernel(gm::Cplx<Real> const * fcol, const size_t np, const unsigned int cols, const unsigned int nf, const unsigned int g, const size_t area, const size_t rowsPer, const unsigned int LP, const size_t vol, gm::Cplx<Real> * fxc) {
				extern __shared__ __align__(16) unsigned char spreadSmem[];
				gm::Cplx<Real>* tile = reinterpret_cast<gm::Cplx<Real>*>(spreadSmem);//tile[c * RB + r]
				const gm::Cplx<Real> zero{0, 0};
				const size_t       rowsTot = np * rowsPer;
				const size_t       tiles   = (rowsTot + RB - 1) / RB;
				const unsigned int tid     = threadIdx.y * blockDim.x + threadIdx.x;
				const unsigned int nt      = blockDim.x * blockDim.y;
				const unsigned int step    = blockDim.x * g;//order step per loop over f
				const unsigned int dc      = step / nf;//column step per loop over f
				const unsigned int dr      = step % nf;//remainder step per loop over f
				for(size_t t = blockIdx.x; t < tiles; t += gridDim.x) {
					const size_t g0 = t * RB;//first output row of the tile
					const size_t p0 = g0 / rowsPer;
					const size_t r0 = g0 - p0 * rowsPer;

					//read the non zero columns of the rows (a tile may straddle two patterns)
					for(unsigned int idx = tid; idx < cols * RB; idx += nt) {
						const unsigned int c = idx / RB;
						const unsigned int r = idx % RB;
						size_t p  = p0;
						size_t rr = r0 + r;
						if(rr >= rowsPer) {rr -= rowsPer; ++p;}
						tile[idx] = p < np ? fcol[(p * cols + c) * area + rr] : zero;
					}
					__syncthreads();

					//write the rows
					if(g0 + threadIdx.y < rowsTot) {
						size_t p  = p0;
						size_t rr = r0 + threadIdx.y;
						if(rr >= rowsPer) {rr -= rowsPer; ++p;}
						gm::Cplx<Real>* out = fxc + p * vol + rr * LP;
						unsigned int c   = (threadIdx.x * g) / nf;//m / nf
						unsigned int rem = (threadIdx.x * g) % nf;//m % nf
						for(unsigned int f = threadIdx.x; f < LP; f += blockDim.x) {
							out[f] = 0 == rem ? tile[c * RB + threadIdx.y] : zero;
							c += dc;
							rem += dr;
							if(rem >= nf) {rem -= nf; ++c;}
						}
					}
					__syncthreads();
				}
			}

			//@brief: launch spreadKernel with as many rows per block as fit in the shared memory
			template <typename Real>
			void spreadSpectra(gm::Cplx<Real> const * fcol, const size_t np, const size_t cols, const size_t nf, const gm::Period& pr, const size_t vol, gm::Cplx<Real> * fxc, cudaStream_t strm) {
				const size_t rowsTot = np * pr.rows();
				const size_t lim     = 48 * 1024;//shared memory without opting in
				const size_t bytes   = sizeof(gm::Cplx<Real>) * cols;
				const size_t area    = pr.slP * pr.slP;
				if(bytes * 8 <= lim) {
					spreadKernel<Real, 8><<<gridFor((rowsTot + 7) / 8, 1), dim3(32, 8), bytes * 8, strm>>>(fcol, np, (unsigned int)cols, (unsigned int)nf, (unsigned int)pr.g, area, pr.rows(), (unsigned int)pr.LP, vol, fxc);
				} else if(bytes * 4 <= lim) {
					spreadKernel<Real, 4><<<gridFor((rowsTot + 3) / 4, 1), dim3(32, 4), bytes * 4, strm>>>(fcol, np, (unsigned int)cols, (unsigned int)nf, (unsigned int)pr.g, area, pr.rows(), (unsigned int)pr.LP, vol, fxc);
				} else {
					spreadKernel<Real, 1><<<gridFor(rowsTot, 1), dim3(32, 1), bytes, strm>>>(fcol, np, (unsigned int)cols, (unsigned int)nf, (unsigned int)pr.g, area, pr.rows(), (unsigned int)pr.LP, vol, fxc);
				}
			}

			//@brief: block wide arg max reduction (all threads get the result)
			template <typename Real, int BLOCK>
			__device__ void blockArgMax(Real& v, uint64_t& i) {
				__shared__ Real     sv[BLOCK];
				__shared__ uint64_t si[BLOCK];
				sv[threadIdx.x] = v;
				si[threadIdx.x] = i;
				__syncthreads();
				for(int s = BLOCK / 2; s > 0; s /= 2) {
					if(threadIdx.x < s) {
						if(gm::better(sv[threadIdx.x + s], si[threadIdx.x + s], sv[threadIdx.x], si[threadIdx.x])) {
							sv[threadIdx.x] = sv[threadIdx.x + s];
							si[threadIdx.x] = si[threadIdx.x + s];
						}
					}
					__syncthreads();
				}
				v = sv[0];
				i = si[0];
				__syncthreads();
			}

			const int PeakBlock = 256;

			//@brief: first pass of (normalized) arg max over each pattern's cross correlation grid
			//@note : xc (and rDen) hold one period along m (gm::Period, len values): the indices here are period grid indices
			template <typename Real>
			__global__ void peakPartialKernel(Real const * xc, Real const * rDen, const size_t len, const size_t xStr, Real * pv, uint64_t * pi) {
				const size_t p = blockIdx.y;
				Real const * x = xc + p * xStr;
				Real     bv = negInf<Real>();
				uint64_t bi = ~uint64_t(0);
				for(size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < len; i += (size_t)gridDim.x * blockDim.x) {
					const Real v = rDen ? x[i] * rDen[i] : x[i];
					if(gm::better(v, (uint64_t)i, bv, bi)) {bv = v; bi = i;}
				}
				blockArgMax<Real, PeakBlock>(bv, bi);
				if(0 == threadIdx.x) {
					pv[p * gridDim.x + blockIdx.x] = bv;
					pi[p * gridDim.x + blockIdx.x] = bi;
				}
			}

			//@brief: final pass of arg max + neighborhood extraction
			//@note : the arg max is a period grid index; the peak location and its neighborhood are full grid indices, read
			//        from the period grid (gm::Period::reduced)
			template <typename Real>
			__global__ void peakFinalKernel(Real const * pv, uint64_t const * pi, const unsigned int nPart, Real const * xc, Real const * rDen, const gm::Period pr, const size_t xStr, Peak<Real> * out, const size_t stride, const size_t phase) {
				const size_t len = pr.len();
				const size_t p = blockIdx.x;
				Real     bv = negInf<Real>();
				uint64_t bi = ~uint64_t(0);
				for(unsigned int i = threadIdx.x; i < nPart; i += blockDim.x) {
					if(gm::better(pv[p * nPart + i], pi[p * nPart + i], bv, bi)) {
						bv = pv[p * nPart + i];
						bi = pi[p * nPart + i];
					}
				}
				blockArgMax<Real, PeakBlock>(bv, bi);

				Real const * x = xc + p * xStr;
				__shared__ size_t nh[27];
				__shared__ uint64_t idx;
				if(0 == threadIdx.x) {
					//serial scan semantics: a NaN in the first element is never replaced (and nothing found means the first element)
					const Real v0 = rDen ? x[0] * rDen[0] : x[0];
					idx = (isnan(v0) || bi >= len) ? 0 : pr.full(bi);
					gm::neighborhood((size_t)idx, pr.slP, pr.bwP, nh);
					out[p * stride + phase].idx = idx;
				}
				__syncthreads();
				if(threadIdx.x < 27) {
					const size_t j = pr.reduced(nh[threadIdx.x]);
					out[p * stride + phase].nh[threadIdx.x] = rDen ? x[j] * rDen[j] : x[j];
				}
			}

			//@brief: a single real space correlation evaluation
			template <typename Real>
			struct EvalJob {
				gm::Cplx<Real> const * f     ;//first  function harmonics
				gm::Cplx<Real> const * g     ;//second function harmonics
				Real                   eu[3] ;//orientation
				int                    mirror;//mirror in first function
				int                    nf    ;//rotational symmetry of first function
				int                    active;//should this job be evaluated
			};

			const int EvalBlock = 128;

			//@brief: partial sums of correlation (and derivatives) for a set of evaluation jobs
			template <typename Real>
			__global__ void evalKernel(EvalJob<Real> const * jobs, const int bw, const int der, Real const * pE, Real const * pW, Real const * pB, Real * partial) {
				const EvalJob<Real> job = jobs[blockIdx.y];
				Real wrk[10] = {0,0,0,0,0,0,0,0,0,0};
				if(job.active) {
					gm::EvalCtx<Real> c;
					c.init(job.eu, bw, job.nf, 0 != job.mirror, 0 != der, pE, pW, pB, true);//pW / pB in the layout of gm::symWigTable
					const int np = c.numPairs();
					for(int q = blockIdx.x * blockDim.x + threadIdx.x; q < np; q += gridDim.x * blockDim.x) {
						//align the loops over j of the warp to its smallest start: the threads then read neighboring table entries
						const unsigned int mask = __activemask();
						const int s = c.pairStart(q);
#if __CUDA_ARCH__ >= 800
						const int jA = __reduce_min_sync(mask, s);
#else
						int jA = s;
						for(unsigned int mm = mask; mm; mm &= mm - 1) jA = min(jA, __shfl_sync(mask, s, __ffs(mm) - 1));
#endif
						gm::accumulatePair(c, q, job.f, job.g, wrk, jA);
					}
				}

				//block reduction of the 10 accumulators (fixed order for reproducibility)
				__shared__ Real sh[EvalBlock];
				Real* out = partial + ((size_t)blockIdx.y * gridDim.x + blockIdx.x) * 10;
				const int nv = der ? 10 : 1;
				#pragma unroll
				for(int v = 0; v < 10; v++) {
					if(v >= nv) break;
					sh[threadIdx.x] = wrk[v];
					__syncthreads();
					for(int s = EvalBlock / 2; s > 0; s /= 2) {
						if(threadIdx.x < s) sh[threadIdx.x] += sh[threadIdx.x + s];
						__syncthreads();
					}
					if(0 == threadIdx.x) out[v] = sh[0];
					__syncthreads();
				}
			}

			//@brief: sum partials over splits
			template <typename Real>
			__device__ void sumPartials(Real const * partial, const size_t job, const int splits, const int nv, Real wrk[10]) {
				for(int v = 0; v < 10; v++) wrk[v] = 0;
				for(int s = 0; s < splits; s++) {
					Real const * p = partial + (job * splits + s) * 10;
					for(int v = 0; v < nv; v++) wrk[v] += p[v];
				}
			}

			//@brief: reduce partial derivatives and take a newton step for every active refinement
			template <typename Real>
			__global__ void newtonKernel(Real const * partial, const int splits, const size_t n, const size_t slP, const Real eps, gm::NewtonState<Real> * st, EvalJob<Real> * jobs, int * nActive) {
				for(size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < n; i += (size_t)gridDim.x * blockDim.x) {
					gm::NewtonState<Real>& s = st[i];
					if(gm::Active != s.status) continue;
					Real wrk[10];
					sumPartials(partial, i, splits, 10, wrk);
					s.update(wrk, slP, eps);
					for(int j = 0; j < 3; j++) jobs[i].eu[j] = s.eu[j];
					jobs[i].active = gm::Active == s.status ? 1 : 0;
					if(jobs[i].active) atomicAdd(nActive, 1);
				}
			}

			//@brief: reduce partial correlations (no derivatives)
			template <typename Real>
			__global__ void valueKernel(Real const * partial, const int splits, const size_t n, Real * out) {
				for(size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < n; i += (size_t)gridDim.x * blockDim.x) {
					Real wrk[10];
					sumPartials(partial, i, splits, 1, wrk);
					out[i] = wrk[0];
				}
			}

			//@brief: convert an array to another precision (complex values are converted as pairs of reals)
			template <typename To, typename From>
			__global__ void convertKernel(From const * in, const size_t n, To * out) {
				for(size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < n; i += (size_t)gridDim.x * blockDim.x) out[i] = (To)in[i];
			}

			//@brief      : convert device data to another precision (on a stream)
			//@param in   : input values
			//@param n    : number of values
			//@param out  : output values
			//@param strm : stream
			template <typename To, typename From>
			void convert(From const * in, const size_t n, To * out, cudaStream_t strm = 0) {
				if(0 == n) return;
				convertKernel<To, From><<<gridFor(n, 256), 256, 0, strm>>>(in, n, out);
				check(cudaGetLastError(), "precision conversion");
			}

			template <typename To, typename From>
			void convert(gm::Cplx<From> const * in, const size_t n, gm::Cplx<To> * out, cudaStream_t strm = 0) {
				convert<To, From>((From const*)in, 2 * n, (To*)out, strm);
			}

		}//anonymous namespace

		////////////////////////////////////////////////////////////////////////
		//                            DeviceData                              //
		////////////////////////////////////////////////////////////////////////

		template <typename Real>
		struct DeviceData {
			struct Phase {
				DevBuf< gm::Cplx<Real> > fm[2];//compact FM tables of the parity groups (gm::Compact)
				DevBuf< gm::Cplx<Real> > flm ;//reference harmonics
				DevBuf< gm::Cplx<Real> > flm2;//reference^2 harmonics (normalized only)
				DevBuf< gm::Cplx<Real> > mlm ;//window harmonics (normalized only)
				DevBuf< Real           > rDen;//reciprocal normalization (normalized only)
				DevBuf< gm::Cplx<float>> fmF[2];//single precision FM tables (mixed precision only)
				DevBuf< float          > rDenF;//single precision reciprocal normalization (mixed precision, normalized only)
				bool                     mir ;
				int                      nf  ;
				gm::Compact              cp{0, 1, false};//non zero rows / terms of the GEMMs
				bool                     norm;
				Real                     mlm0;//real part of mlm[0]
			};

			int                                  dev ;
			size_t                               bw  ;
			size_t                               slP ;
			size_t                               bwP ;
			DevBuf<Real>                         wig ;//d^j_{k,m}(pi/2) transposed table
			DevBuf<Real>                         pE, pW, pB;//tables for wigner recursion
			DevBuf<float>                        wigF;//single precision copy of wig (mixed precision only)
			bool                                 low = false;//mixed precision: the correlation grid (GEMMs, FFTs, peak search) in single precision
			std::vector< std::unique_ptr<Phase> > phases;

			size_t gridLen() const {return bwP * slP * slP;}
			size_t gridStr() const {return (gridLen() + 63) / 64 * 64;}//per pattern stride of real grids (cuFFT needs aligned real pointers)
			size_t fxcLen () const {return slP * slP * bwP;}
			size_t cols   (const int nf) const {return (bwP + nf - 1) / nf;}//non zero columns of a phase's spectrum
			size_t colMax () const {size_t c = 0; for(const auto& p : phases) c = std::max(c, cols(p->nf)); return c;}
		};

		template <typename Real>
		std::shared_ptr< DeviceData<Real> > makeDeviceData(const int device, const Tables<Real>& tbl, const std::vector< PhaseSpec<Real> >& phases, const bool lowPrecision) {
			if(phases.empty()) throw std::runtime_error("no phases for GPU indexing");
			const size_t bw = tbl.bw;
			if(tbl.slP < 2 * bw - 1) throw std::runtime_error("cross correlation grid too small for bandwidth");
			if(tbl.wig.size() != bw * bw * bw || tbl.pE.size() != bw * bw || tbl.pW.size() != bw * bw * bw || tbl.pB.size() != bw * bw * bw) throw std::runtime_error("wigner table size mismatch");
			DeviceScope scope(device);
			std::shared_ptr< DeviceData<Real> > d = std::make_shared< DeviceData<Real> >();
			d->dev = device;
			d->bw  = bw;
			d->slP = tbl.slP;
			d->bwP = d->slP / 2 + 1;
			d->low = lowPrecision && sizeof(Real) > sizeof(float);//already single precision otherwise

			//wigner tables (built on the host exactly as the CPU implementation does)
			d->wig.upload(tbl.wig.data(), tbl.wig.size());
			d->pE .upload(tbl.pE .data(), tbl.pE .size());
			{//refinement tables in the symmetric layout (contiguous reads across a warp, see gm::symWigTable)
				std::vector<Real> sym(bw * bw * bw);
				gm::symWigTable(bw, tbl.pW.data(), sym.data());
				d->pW.upload(sym.data(), sym.size());
				gm::symWigTable(bw, tbl.pB.data(), sym.data());
				d->pB.upload(sym.data(), sym.size());
			}

			for(const PhaseSpec<Real>& ps : phases) {
				if(ps.flm.size() < bw * bw) throw std::runtime_error("phase harmonics smaller than bandwidth");
				std::unique_ptr< typename DeviceData<Real>::Phase > p(new typename DeviceData<Real>::Phase());
				p->mir  = ps.mirror;
				p->nf   = (int)std::max<size_t>(1, ps.nFold);
				p->norm = ps.normalized;
				p->mlm0 = 0;
				p->flm.upload((gm::Cplx<Real> const*)ps.flm.data(), bw * bw);
				if(ps.normalized) {
					if(ps.flm2.size() < bw * bw || ps.mlm.size() < bw * bw) throw std::runtime_error("missing normalization harmonics");
					if(ps.rDen.size() != d->gridLen()) throw std::runtime_error("normalization grid size mismatch");
					p->flm2.upload((gm::Cplx<Real> const*)ps.flm2.data(), bw * bw);
					p->mlm .upload((gm::Cplx<Real> const*)ps.mlm .data(), bw * bw);
					//one period along m (gm::Period), the layout of the correlation grid
					const gm::Period pr(d->slP, (size_t)p->nf);
					std::vector<Real> rd(pr.len());
					for(size_t i = 0; i < rd.size(); i++) rd[i] = ps.rDen[pr.full(i)];
					p->rDen.upload(rd.data(), rd.size());
					p->mlm0 = ps.mlm[0].real();
				}
				p->cp = gm::Compact(bw, (size_t)p->nf, p->mir);
				for(size_t q = 0; q < p->cp.groups(); q++) {
					const size_t len = bw * p->cp.rows(q) * p->cp.cols(q);
					if(0 == len) continue;
					p->fm[q].resize(len);
					buildFmKernel<Real><<<gridFor(len, 256), 256>>>(p->flm.ptr, d->wig.ptr, p->cp, q, p->fm[q].ptr);
					check(cudaGetLastError(), "building reference tables");
					if(d->low) {//tables are built in full precision, then rounded once
						p->fmF[q].resize(len);
						convert<float, Real>(p->fm[q].ptr, len, p->fmF[q].ptr);
					}
				}
				if(d->low) {
					if(ps.normalized) {
						const size_t n = gm::Period(d->slP, (size_t)p->nf).len();
						p->rDenF.resize(n);
						convert<float, Real>(p->rDen.ptr, n, p->rDenF.ptr);
					}
				}
				d->phases.push_back(std::move(p));
			}
			if(d->low) {
				d->wigF.resize(tbl.wig.size());
				convert<float, Real>(d->wig.ptr, tbl.wig.size(), d->wigF.ptr);
			}
			check(cudaDeviceSynchronize(), "uploading phase data");
			return d;
		}

		////////////////////////////////////////////////////////////////////////
		//                               Engine                               //
		////////////////////////////////////////////////////////////////////////

		//@brief: work space + FFT plans of the cross correlation grid in precision C
		template <typename C>
		struct Pipe {
			DevBuf< gm::Cplx<C> >      gln ;//spectra in precision C (only when C differs from the input precision)
			DevBuf< gm::Cplx<C> >      gn  ;
			DevBuf< gm::Cplx<C> >      cm  ;
			DevBuf< gm::Cplx<C> >      fcol;//non zero columns of the spectra, contiguous for the 2D FFTs ([p][col][k][n])
			DevBuf< gm::Cplx<C> >      fxc ;
			DevBuf< C           >      xc  ;
			DevBuf< C           >      pv  ;
			DevBuf< uint64_t    >      pi  ;
			DevBuf< Peak<C>     >      pk  ;
			HostBuf< Peak<C>    >      hPk ;
			std::map<size_t, cufftHandle> c2r;//real FFT plans for each period along m (gm::Period::L)
			std::map<int, cufftHandle> c2c;//2D plans for each rotational symmetry

			void destroy() {
				for(auto& p : c2c) cufftDestroy(p.second);
				c2c.clear();
				for(auto& p : c2r) cufftDestroy(p.second);
				c2r.clear();
			}

			//@brief: bytes needed per pattern of batch
			static size_t bytesPerPattern(const size_t bw, const size_t slP, const size_t bwP, const size_t kc, const size_t nPrt, const size_t nPhs, const bool ownGln, const size_t colMax) {
				return sizeof(gm::Cplx<C>) * ((ownGln ? bw * bw : 0) //gln copy
				                            + kc * 2 * bw * bw * 2 //gn + cm
				                            + slP * slP * colMax   //fcol
				                            + slP * slP * bwP     )//fxc
				     + sizeof(C) * (bwP * slP * slP + 64)          //xc (padded stride)
				     + (sizeof(C) + sizeof(uint64_t)) * nPrt       //arg max partials
				     + sizeof(Peak<C>) * nPhs * 2;                 //peaks (device + host)
			}

			//@brief: allocate work space and build plans
			template <typename Real>
			void setup(const DeviceData<Real>& d, const size_t maxBatch, const size_t kc, const unsigned int nPrt, const bool ownGln, cudaStream_t strm) {
				const size_t bw = d.bw;
				if(ownGln) gln.resize(maxBatch * bw * bw);
				gn  .resize(kc * maxBatch * 2 * bw * bw);
				cm  .resize(kc * maxBatch * 2 * bw * bw);
				fcol.resize(maxBatch * d.colMax() * d.slP * d.slP);
				fxc .resize(maxBatch * d.fxcLen());
				xc  .resize(maxBatch * d.gridStr());
				pv  .resize(maxBatch * nPrt);
				pi  .resize(maxBatch * nPrt);
				pk  .resize(maxBatch * d.phases.size());
				hPk .resize(maxBatch * d.phases.size());

				//FFT plans (mirroring the advanced layouts of fft::SepRealFFT3D)
				const int slP = (int)d.slP;
				const int bwP = (int)d.bwP;
				for(const auto& p : d.phases) {
					//real transforms of one period along m (the grid repeats every L points, see gm::Period)
					const gm::Period pr(d.slP, (size_t)p->nf);
					if(c2r.count(pr.L)) continue;
					int n[1]  = {(int)pr.L};
					int ib[1] = {(int)pr.LP};
					int ob[1] = {(int)pr.L};
					cufftHandle h;
					check(cufftPlanMany(&h, 1, n, ib, 1, (int)pr.LP, ob, 1, (int)pr.L, Lib<C>::c2r, bwP * slP), "real FFT plan");
					check(cufftSetStream(h, strm), "real FFT stream");
					c2r[pr.L] = h;
				}
				for(const auto& p : d.phases) {
					if(c2c.count(p->nf)) continue;
					//2D transforms of the non zero columns, each contiguous (columns that are systemic zeros from rotational symmetry are skipped)
					int n[2]  = {slP, slP};
					const int cols = (int)d.cols(p->nf);
					cufftHandle h;
					check(cufftPlanMany(&h, 2, n, NULL, 1, slP * slP, NULL, 1, slP * slP, Lib<C>::c2c, cols), "complex FFT plan");
					check(cufftSetStream(h, strm), "complex FFT stream");
					c2c[p->nf] = h;
				}
			}

			//@brief     : compute the cross correlation grid of the spectra with a phase and extract peaks
			//@param g   : pattern spectra (np * bw * bw)
			//@param cp  : non zero rows / terms of the phase's GEMMs
			//@param fm  : compact FM tables of the phase (per parity group)
			//@param wig : wigner table
			//@param rDen: reciprocal normalization (null for unnormalized correlation)
			//@param nf  : rotational symmetry of the phase
			//@param phs : index of the phase
			//@param nPh : number of phases
			template <typename Real>
			void correlatePhase(const DeviceData<Real>& d, gm::Cplx<C> const * g, const gm::Compact cp, gm::Cplx<C> const * const fm[2], C const * wig, C const * rDen, const int nf, const size_t phs, const size_t np, const size_t kc, const unsigned int nPrt, cublasHandle_t blas, cudaStream_t strm) {
				const size_t bw   = d.bw;
				const size_t slP  = d.slP;
				const size_t bwP  = d.bwP;
				const size_t vol  = d.fxcLen();
				const size_t xStr = d.gridStr();
				const size_t rows = np * 2 * bw;

				const size_t cols = d.cols(nf);
				const size_t area = slP * slP;

				//zero the columns (zero padding is never written)
				check(cudaMemsetAsync(fcol.ptr, 0, sizeof(gm::Cplx<C>) * cols * area * np, strm), "zeroing spectra");

				//build FFT of cross correlation slice by slice, for each parity group of rows
				for(size_t q = 0; q < cp.groups(); q++) {
					const size_t nm = cp.rows(q);
					const size_t nj = cp.cols(q);
					if(0 == nm || 0 == nj) continue;
					for(size_t k0 = 0; k0 < bw; k0 += kc) {
						const size_t kn = std::min(kc, bw - k0);
						buildGnKernel<C><<<gridFor(kn * np * 2 * bw * nj, 256), 256, 0, strm>>>(g, wig, cp, q, k0, kn, np, gn.ptr);
						check(cudaGetLastError(), "building pattern tables");
						for(size_t kk = 0; kk < kn; kk++) {
							const size_t k  = k0 + kk;
							const size_t t0 = cp.tStart(q, k);//terms with j < k are systemic zeros
							gm::Cplx<C>* ck = cm.ptr + kk * rows * nm;
							if(t0 >= nj) {//no terms left: the dot products are zero
								check(cudaMemsetAsync(ck, 0, sizeof(gm::Cplx<C>) * rows * nm, strm), "zeroing empty slice");
								continue;
							}
							//C^T (rows of group x patterns) = FM_k^T (rows x terms) * GN_k (terms x patterns)
							check(Lib<C>::gemm(blas, CUBLAS_OP_T, CUBLAS_OP_N, (int)nm, (int)rows, (int)(nj - t0),
							                   fm[q] + k * nm * nj + t0, (int)nj,
							                   gn.ptr + kk * rows * nj + t0, (int)nj,
							                   ck, (int)nm), "spectra GEMM");
						}
						scatterKernel<C><<<gridFor(kn * np * bw * nm, 256), 256, 0, strm>>>(cm.ptr, cp, q, k0, kn, np, slP, cols, fcol.ptr);
						check(cudaGetLastError(), "scattering spectra");
					}
				}

				//inverse FFT: complex transforms over (k, n) of the non zero columns, spread into the real FFT layout,
				//then real transforms along m for the lower half of euler space
				cufftHandle p2 = c2c.at(nf);
				for(size_t p = 0; p < np; p++) {
					const cufftResult e2 = Lib<C>::execC2C(p2, fcol.ptr + p * cols * area);
					if(CUFFT_SUCCESS != e2) check(e2, ("2D inverse FFT (pattern " + std::to_string(p) + " of " + std::to_string(np) + ")").c_str());
				}
				//the grid repeats every L points along m: transform and search one period
				const gm::Period pr(slP, (size_t)nf);
				spreadSpectra<C>(fcol.ptr, np, cols, (size_t)nf, pr, vol, fxc.ptr, strm);
				check(cudaGetLastError(), "spreading spectra");
				cufftHandle p1 = c2r.at(pr.L);
				for(size_t p = 0; p < np; p++) {
					const cufftResult e1 = Lib<C>::execC2R(p1, fxc.ptr + p * vol, xc.ptr + p * xStr);
					if(CUFFT_SUCCESS != e1) check(e1, ("1D inverse real FFT (pattern " + std::to_string(p) + " of " + std::to_string(np) + ")").c_str());
				}

				//arg max and neighborhood extraction
				peakPartialKernel<C><<<dim3(nPrt, (unsigned int)np), PeakBlock, 0, strm>>>(xc.ptr, rDen, pr.len(), xStr, pv.ptr, pi.ptr);
				check(cudaGetLastError(), "peak search");
				peakFinalKernel<C><<<(unsigned int)np, PeakBlock, 0, strm>>>(pv.ptr, pi.ptr, nPrt, xc.ptr, rDen, pr, xStr, pk.ptr, d.phases.size(), phs);
				check(cudaGetLastError(), "peak extraction");
			}
		};

		template <typename Real>
		struct Engine<Real>::Impl {
			std::shared_ptr< DeviceData<Real> > dd;
			size_t                              maxB;//maximum patterns per batch
			size_t                              kc  ;//slices per GEMM chunk
			unsigned int                        nPrt;//partial blocks per pattern for arg max
			cudaStream_t                        strm = nullptr;
			cublasHandle_t                      blas = nullptr;

			size_t                              nSpec = 0;//number of spectra currently uploaded

			DevBuf< gm::Cplx<Real> >            gln ;//spectra in full precision (refinement always uses these)
			HostBuf< gm::Cplx<Real> >           hGln;
			Pipe<Real>                          pd  ;//correlation grid in full precision
			Pipe<float>                         pf  ;//correlation grid in single precision (mixed precision)

			//refinement work space
			DevBuf< EvalJob<Real>          >    jobs;
			DevBuf< gm::NewtonState<Real>  >    st  ;
			DevBuf< Real                   >    part;
			DevBuf< Real                   >    val ;
			DevBuf< int                    >    nAct;
			HostBuf< EvalJob<Real>         >    hJobs;
			HostBuf< gm::NewtonState<Real> >    hSt ;
			HostBuf< Real                  >    hVal;
			HostBuf< int                   >    hAct;

			~Impl() {
				if(0 != dd.get()) {
					cudaSetDevice(dd->dev);
					pd.destroy();
					pf.destroy();
					if(blas) cublasDestroy(blas);
					if(strm) cudaStreamDestroy(strm);
				}
			}

			//@brief: bytes needed per pattern of batch
			size_t bytesPerPattern() const {
				const DeviceData<Real>& d = *dd;
				const size_t nPh = d.phases.size();
				const size_t gl  = sizeof(gm::Cplx<Real>) * d.bw * d.bw * 2;//full precision spectra (device + host)
				if(d.low) return gl + sizeof(Peak<Real>) * nPh + Pipe<float>::bytesPerPattern(d.bw, d.slP, d.bwP, kc, nPrt, nPh, true , d.colMax());
				else      return gl                            + Pipe<Real >::bytesPerPattern(d.bw, d.slP, d.bwP, kc, nPrt, nPh, false, d.colMax());
			}

			void sync() {check(cudaStreamSynchronize(strm), "stream synchronize");}

			//@brief: evaluate a list of jobs (partial sums in part)
			int launchEval(const size_t n, const bool der) {
				const DeviceData<Real>& d = *dd;
				int sms = 1;
				cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, d.dev);
				//enough blocks to fill the device, but not more blocks than pairs
				const size_t pairs = d.bw * d.bw;
				int splits = (int) std::max<size_t>(1, std::min<size_t>((size_t)sms * 8 / std::max<size_t>(n, 1) + 1, (pairs + EvalBlock - 1) / EvalBlock));
				splits = std::min(splits, 64);
				part.resize(n * splits * 10);
				for(size_t j0 = 0; j0 < n; j0 += 65535) {//grid y dimension limit
					const size_t nj = std::min<size_t>(65535, n - j0);
					evalKernel<Real><<<dim3(splits, (unsigned int)nj), EvalBlock, 0, strm>>>(jobs.ptr + j0, (int)d.bw, der ? 1 : 0, d.pE.ptr, d.pW.ptr, d.pB.ptr, part.ptr + j0 * splits * 10);
				}
				check(cudaGetLastError(), "correlation evaluation");
				return splits;
			}
		};

		template <typename Real>
		Engine<Real>::Engine(std::shared_ptr< DeviceData<Real> > data, size_t maxBatch, const size_t share) : impl(new Impl()) {
			if(!data) throw std::runtime_error("null device data");
			impl->dd = data;
			const DeviceData<Real>& d = *data;
			DeviceScope scope(d.dev);

			impl->kc   = std::min<size_t>(d.bw, 16);
			impl->nPrt = 64;
			check(cudaStreamCreateWithFlags(&impl->strm, cudaStreamNonBlocking), "stream creation");
			check(cublasCreate(&impl->blas), "cuBLAS initialization");
			check(cublasSetStream(impl->blas, impl->strm), "cuBLAS stream");

			//choose batch size from free memory if needed
			const size_t perPat = impl->bytesPerPattern();
			if(0 == maxBatch) {
				size_t freeMem = 0, totMem = 0;
				check(cudaMemGetInfo(&freeMem, &totMem), "cudaMemGetInfo");
				const size_t budget = (size_t)(double(freeMem) * 0.75) / std::max<size_t>(share, 1);
				const size_t reserve = (d.low ? sizeof(gm::Cplx<float>) : sizeof(gm::Cplx<Real>)) * d.fxcLen() * 2;//cuFFT work space + slack
				maxBatch = budget > reserve ? (budget - reserve) / perPat : 0;
				maxBatch = std::min<size_t>(maxBatch, 64);
				if(0 == maxBatch) throw std::runtime_error("insufficient GPU memory for even a single pattern");
			}
			impl->maxB = maxBatch;

			//allocate work space and build FFT plans
			const size_t bw = d.bw;
			impl->gln .resize(maxBatch * bw * bw);
			impl->hGln.resize(maxBatch * bw * bw);
			impl->nAct.resize(1);
			impl->hAct.resize(1);
			if(d.low) impl->pf.setup(d, maxBatch, impl->kc, impl->nPrt, true , impl->strm);
			else      impl->pd.setup(d, maxBatch, impl->kc, impl->nPrt, false, impl->strm);
		}

		template <typename Real> Engine<Real>::~Engine() {}

		template <typename Real> size_t Engine<Real>::maxBatch () const {return impl->maxB;}
		template <typename Real> size_t Engine<Real>::numPhases() const {return impl->dd->phases.size();}
		template <typename Real> int    Engine<Real>::device   () const {return impl->dd->dev;}
		template <typename Real> size_t Engine<Real>::cubeSize () const {return impl->dd->slP;}
		template <typename Real> bool   Engine<Real>::mixedPrecision() const {return impl->dd->low;}

		template <typename Real>
		void Engine<Real>::correlate(std::complex<Real> const * gln, const size_t cnt, Peak<Real> * pk) {
			if(cnt > impl->maxB) throw std::runtime_error("GPU batch too large");
			if(0 == cnt) return;
			const DeviceData<Real>& d = *impl->dd;
			DeviceScope scope(d.dev);
			const size_t nSp = cnt * d.bw * d.bw;
			std::copy((gm::Cplx<Real> const*)gln, (gm::Cplx<Real> const*)gln + nSp, impl->hGln.ptr);
			check(cudaMemcpyAsync(impl->gln.ptr, impl->hGln.ptr, nSp * sizeof(gm::Cplx<Real>), cudaMemcpyHostToDevice, impl->strm), "uploading spectra");
			impl->nSpec = cnt;
			Impl& I = *impl;
			const size_t nPh = d.phases.size();
			const size_t nPk = cnt * nPh;
			if(d.low) {
				convert<float, Real>(I.gln.ptr, nSp, I.pf.gln.ptr, I.strm);
				for(size_t p = 0; p < nPh; p++) {
					const typename DeviceData<Real>::Phase& ph = *d.phases[p];
					gm::Cplx<float> const * fm[2] = {ph.fmF[0].ptr, ph.fmF[1].ptr};
					I.pf.correlatePhase(d, I.pf.gln.ptr, ph.cp, fm, d.wigF.ptr, ph.norm ? ph.rDenF.ptr : nullptr, ph.nf, p, cnt, I.kc, I.nPrt, I.blas, I.strm);
				}
				check(cudaMemcpyAsync(I.pf.hPk.ptr, I.pf.pk.ptr, nPk * sizeof(Peak<float>), cudaMemcpyDeviceToHost, I.strm), "downloading peaks");
				I.sync();
				for(size_t i = 0; i < nPk; i++) {
					pk[i].idx = I.pf.hPk.ptr[i].idx;
					for(int j = 0; j < 27; j++) pk[i].nh[j] = (Real)I.pf.hPk.ptr[i].nh[j];
				}
			} else {
				for(size_t p = 0; p < nPh; p++) {
					const typename DeviceData<Real>::Phase& ph = *d.phases[p];
					gm::Cplx<Real> const * fm[2] = {ph.fm[0].ptr, ph.fm[1].ptr};
					I.pd.correlatePhase(d, I.gln.ptr, ph.cp, fm, d.wig.ptr, ph.rDen.ptr, ph.nf, p, cnt, I.kc, I.nPrt, I.blas, I.strm);
				}
				check(cudaMemcpyAsync(I.pd.hPk.ptr, I.pd.pk.ptr, nPk * sizeof(Peak<Real>), cudaMemcpyDeviceToHost, I.strm), "downloading peaks");
				I.sync();
				std::copy(I.pd.hPk.ptr, I.pd.hPk.ptr + nPk, pk);
			}
		}

		template <typename Real>
		void Engine<Real>::refine(RefineJob<Real> * job, const size_t cnt, const Real eps) {
			if(0 == cnt) return;
			const DeviceData<Real>& d = *impl->dd;
			DeviceScope scope(d.dev);
			Impl& I = *impl;
			const size_t bw = d.bw;
			const int maxIter = 15;//same as Correlator::refinePeak

			//build jobs and initial states
			I.hJobs.resize(cnt * 3);
			I.hSt  .resize(cnt);
			I.jobs .resize(cnt * 3);
			I.st   .resize(cnt);
			I.val  .resize(cnt * 3);
			I.hVal .resize(cnt * 3);
			for(size_t i = 0; i < cnt; i++) {
				if(job[i].pattern >= I.nSpec) throw std::runtime_error("refinement job references pattern outside of batch");
				if(job[i].phase >= d.phases.size()) throw std::runtime_error("refinement job references invalid phase");
				const typename DeviceData<Real>::Phase& ph = *d.phases[job[i].phase];
				EvalJob<Real>& e = I.hJobs.ptr[i];
				e.f      = ph.flm.ptr;
				e.g      = I.gln.ptr + job[i].pattern * bw * bw;
				e.mirror = ph.mir ? 1 : 0;
				e.nf     = ph.nf;
				e.active = 1;
				for(int j = 0; j < 3; j++) e.eu[j] = job[i].eu[j];
				I.hSt.ptr[i].init(job[i].eu, d.slP);
			}
			check(cudaMemcpyAsync(I.jobs.ptr, I.hJobs.ptr, cnt * sizeof(EvalJob<Real>        ), cudaMemcpyHostToDevice, I.strm), "uploading refinement jobs");
			check(cudaMemcpyAsync(I.st  .ptr, I.hSt  .ptr, cnt * sizeof(gm::NewtonState<Real>), cudaMemcpyHostToDevice, I.strm), "uploading refinement states");

			//newton iterations
			for(int it = 0; it < maxIter; it++) {
				const int splits = I.launchEval(cnt, true);
				check(cudaMemsetAsync(I.nAct.ptr, 0, sizeof(int), I.strm), "zeroing counter");
				newtonKernel<Real><<<gridFor(cnt, 128), 128, 0, I.strm>>>(I.part.ptr, splits, cnt, d.slP, eps, I.st.ptr, I.jobs.ptr, I.nAct.ptr);
				check(cudaGetLastError(), "newton update");
				check(cudaMemcpyAsync(I.hAct.ptr, I.nAct.ptr, sizeof(int), cudaMemcpyDeviceToHost, I.strm), "downloading counter");
				I.sync();
				if(0 == *I.hAct.ptr) break;
			}
			check(cudaMemcpyAsync(I.hSt.ptr, I.st.ptr, cnt * sizeof(gm::NewtonState<Real>), cudaMemcpyDeviceToHost, I.strm), "downloading refinement states");
			I.sync();

			//build follow up evaluations: correlation at start for failures, normalization for normalized correlation
			std::vector<long> iFail(cnt, -1), iMrf(cnt, -1), iMrf2(cnt, -1);
			size_t nEval = 0;
			for(size_t i = 0; i < cnt; i++) {
				gm::NewtonState<Real>& s = I.hSt.ptr[i];
				if(gm::Converged != s.status) {//failed (or, impossibly, still active)
					s.status = gm::Failed;
					std::copy(s.eu0, s.eu0 + 3, s.eu);
				}
				//rebuild the job from its description (hJobs is overwritten in place below so it can't be read back)
				const typename DeviceData<Real>::Phase& ph = *d.phases[job[i].phase];
				EvalJob<Real> e;
				e.f      = ph.flm.ptr;
				e.g      = I.gln.ptr + job[i].pattern * bw * bw;
				e.mirror = ph.mir ? 1 : 0;
				e.nf     = ph.nf;
				e.active = 1;
				for(int j = 0; j < 3; j++) e.eu[j] = s.eu[j];
				if(gm::Failed == s.status) {
					iFail[i] = (long)nEval;
					I.hJobs.ptr[nEval++] = e;
				}
				if(ph.norm) {
					EvalJob<Real> e1 = e;
					e1.f = ph.flm .ptr;
					e1.g = ph.mlm .ptr;
					iMrf[i] = (long)nEval;
					I.hJobs.ptr[nEval++] = e1;
					e1.f = ph.flm2.ptr;
					iMrf2[i] = (long)nEval;
					I.hJobs.ptr[nEval++] = e1;
				}
			}
			if(nEval > 0) {
				check(cudaMemcpyAsync(I.jobs.ptr, I.hJobs.ptr, nEval * sizeof(EvalJob<Real>), cudaMemcpyHostToDevice, I.strm), "uploading evaluations");
				const int splits = I.launchEval(nEval, false);
				valueKernel<Real><<<gridFor(nEval, 128), 128, 0, I.strm>>>(I.part.ptr, splits, nEval, I.val.ptr);
				check(cudaGetLastError(), "evaluation reduction");
				check(cudaMemcpyAsync(I.hVal.ptr, I.val.ptr, nEval * sizeof(Real), cudaMemcpyDeviceToHost, I.strm), "downloading evaluations");
				I.sync();
			}

			//assemble results
			for(size_t i = 0; i < cnt; i++) {
				const gm::NewtonState<Real>& s = I.hSt.ptr[i];
				const typename DeviceData<Real>::Phase& ph = *d.phases[job[i].phase];
				Real c = iFail[i] >= 0 ? I.hVal.ptr[iFail[i]] : s.peak;
				if(ph.norm) c /= gm::denominator(I.hVal.ptr[iMrf[i]], I.hVal.ptr[iMrf2[i]], ph.mlm0);
				job[i].corr = c;
				std::copy(s.eu, s.eu + 3, job[i].eu);
			}
		}

		////////////////////////////////////////////////////////////////////////
		//                              utilities                             //
		////////////////////////////////////////////////////////////////////////

		int deviceCount() {
			int n = 0;
			if(cudaSuccess != cudaGetDeviceCount(&n)) {
				cudaGetLastError();//clear error
				return 0;
			}
			return n;
		}

		std::string deviceDescription(const int device) {
			cudaDeviceProp prop;
			check(cudaGetDeviceProperties(&prop, device), "cudaGetDeviceProperties");
			std::stringstream ss;
			ss << prop.name << " (" << prop.totalGlobalMem / (1024 * 1024) << " MiB, sm_" << prop.major << prop.minor << ", " << prop.multiProcessorCount << " SMs)";
			return ss.str();
		}

		bool available() {return true;}

		//explicit instantiation
		template struct DeviceData<float >;
		template struct DeviceData<double>;
		template class  Engine    <float >;
		template class  Engine    <double>;
		template std::shared_ptr< DeviceData<float > > makeDeviceData<float >(const int, const Tables<float >&, const std::vector< PhaseSpec<float > >&, const bool);
		template std::shared_ptr< DeviceData<double> > makeDeviceData<double>(const int, const Tables<double>&, const std::vector< PhaseSpec<double> >&, const bool);

	}//gpu

}//emsphinx
