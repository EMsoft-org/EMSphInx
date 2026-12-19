/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                     *
 * Copyright (c) 2019-2019, De Graef Group, Carnegie Mellon University *
 * All rights reserved.                                                *
 *                                                                     *
 * Author: William C. Lenthe                                           *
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

#ifndef _EMSPHINX_GPU_XCORR_MATH_H_
#define _EMSPHINX_GPU_XCORR_MATH_H_

//This header holds the per element math used by the GPU spherical cross correlation.
//Everything here is plain C++ marked __host__ __device__ so that it is compiled
//both by nvcc (for the kernels) and by the host compiler (for unit tests that
//check the GPU formulation against the reference CPU implementation in
//sht/sht_xcorr.hpp without requiring a GPU).
//
//The functions intentionally mirror the structure of the CPU code in
//sht/sht_xcorr.hpp and sht/wigner.hpp so that results agree to rounding error.

#ifdef __CUDACC__
	#define EM_HD __host__ __device__ __forceinline__
#else
	#define EM_HD inline
#endif

#include <cmath>
#include <cstdint>
#include <cfloat>

namespace emsphinx {

	namespace gpu {

		namespace math {

			//@brief: minimal complex type that is layout compatible with std::complex<Real>, cuComplex, and cuDoubleComplex
			template <typename Real> struct Cplx { Real x, y; };

			template <typename Real> EM_HD Cplx<Real> cmul (const Cplx<Real> a, const Cplx<Real> b) {return Cplx<Real>{a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x};}
			template <typename Real> EM_HD Cplx<Real> conj (const Cplx<Real> a                    ) {return Cplx<Real>{a.x, -a.y};}
			template <typename Real> EM_HD Cplx<Real> scale(const Cplx<Real> a, const Real s      ) {return Cplx<Real>{a.x * s, a.y * s};}

			//@brief   : compute product of ab * cd and ab * conj(cd) (same as detail::conjMult in sht_xcorr.hpp)
			template <typename Real>
			EM_HD void conjMult(const Cplx<Real> ab, const Cplx<Real> cd, Cplx<Real>& vp, Cplx<Real>& vc) {
				const Real rr = ab.x * cd.x;
				const Real ii = ab.y * cd.y;
				const Real ri = ab.x * cd.y;
				const Real ir = ab.y * cd.x;
				vp.x = rr - ii;
				vc.x = rr + ii;
				vp.y = ir + ri;
				vc.y = ir - ri;
			}

			template <typename Real> struct Consts;
			template <> struct Consts<float > {static EM_HD float  pi() {return 3.14159265358979323846f;} static EM_HD float  eps() {return FLT_EPSILON;}};
			template <> struct Consts<double> {static EM_HD double pi() {return 3.14159265358979323846 ;} static EM_HD double eps() {return DBL_EPSILON;}};

			////////////////////////////////////////////////////////////////////////
			//                  Correlation grid construction                     //
			////////////////////////////////////////////////////////////////////////

			//@brief: layout of the GEMMs that skip systemic zeros of the reference harmonics
			//@note : \hat{f}^j_m == 0 unless m % nf == 0 (rotational symmetry about z), and with a mirror also unless
			//        (m + j) % 2 == 0. The CPU Correlator never computes the columns m % nf != 0 (they stay zero) and
			//        skips the zero terms of the dot products, so the GEMMs are restricted the same way:
			//          rows   : only m = multiples of nf
			//          sums   : with a mirror only j with the parity of m, so the rows are split into parity groups q = m % 2
			//                   (one group when nf is even: every row is even), each GEMM running over j = q, q + 2, ...
			//        Without a mirror there is a single group summing over all j. The skipped terms are exact zeros, so
			//        the grid is unchanged up to the order of summation.
			struct Compact {
				size_t bw ;//bandwidth
				size_t nf ;//rotational symmetry (>= 1)
				bool   mir;//mirror plane in the reference

				EM_HD Compact(const size_t b, const size_t n, const bool m) : bw(b), nf(n > 0 ? n : 1), mir(m) {}

				//@brief: number of parity groups (1 or 2; a group can be empty)
				EM_HD size_t groups() const {return mir ? 2 : 1;}

				//@brief: first row and row step of group q
				EM_HD size_t mFirst(const size_t q) const {return !mir ? 0 : (0 == q ? 0 : (nf % 2 == 1 ? nf : bw));}//no odd multiples of an even nf
				EM_HD size_t mStep (                ) const {return (mir && nf % 2 == 1) ? 2 * nf : nf;}

				//@brief: rows (m values) of group q
				EM_HD size_t rows(const size_t q) const {const size_t f = mFirst(q); return f >= bw ? 0 : (bw - 1 - f) / mStep() + 1;}

				//@brief: m of row i of group q
				EM_HD size_t mOf(const size_t q, const size_t i) const {return mFirst(q) + i * mStep();}

				//@brief: number of j values summed in group q, and the j of compact index t
				EM_HD size_t cols(const size_t q) const {return mir ? (q < bw ? (bw - q + 1) / 2 : 0) : bw;}
				EM_HD size_t jOf (const size_t q, const size_t t) const {return mir ? q + 2 * t : t;}

				//@brief: first compact index t of group q with j >= k (terms with j < k are systemic zeros of the wigner d)
				EM_HD size_t tStart(const size_t q, const size_t k) const {return mir ? (k > q ? (k - q + 1) / 2 : 0) : k;}
			};

			//@brief    : value of the per phase lookup table FM[k][m][j] = \hat{f}^j_m * d^j_{k,m}(pi/2) (zero for j < max(k,m))
			//@param flm: harmonics of reference function (\hat{f}^j_m at m * bw + j)
			//@param wig: d^j_{k,m}(pi/2) table from wigner::dTable(bw, wig, true) (d^j_{k,m} at m * bw * bw + k * bw + j)
			template <typename Real>
			EM_HD Cplx<Real> fmValue(Cplx<Real> const * flm, Real const * wig, const size_t bw, const size_t k, const size_t m, const size_t j) {
				if(j < k || j < m) return Cplx<Real>{0, 0};
				return scale(flm[m * bw + j], wig[m * bw * bw + k * bw + j]);
			}

			//@brief    : value of the per pattern lookup table GN for a single slice k
			//@param gln: harmonics of pattern (\hat{g}^j_n at n * bw + j)
			//@param wig: d^j_{k,m}(pi/2) table from wigner::dTable(bw, wig, true)
			//@param s  : 0 for conj(\hat{g}^j_n) * d^j_{n,k}, 1 for (-1)^j * \hat{g}^j_n * d^j_{n,k} (the conjugate term with the parity of j folded in)
			//@note     : with these tables the (un-signed) dot products of sht_xcorr.hpp Correlator::compute become
			//            v   =                  \sum_j FM[k][m][j] * GN[k][0][n][j]
			//            vnc = (-1)^(k+m) * \sum_j FM[k][m][j] * GN[k][1][n][j]
			//            which are complex matrix products (GEMMs) over j for each slice k
			template <typename Real>
			EM_HD Cplx<Real> gnValue(Cplx<Real> const * gln, Real const * wig, const size_t bw, const size_t k, const size_t n, const size_t j, const int s) {
				if(j < k || j < n) return Cplx<Real>{0, 0};
				const Cplx<Real> g = gln[n * bw + j];
				const Real       w = wig[k * bw * bw + n * bw + j];
				if(0 == s) return Cplx<Real>{g.x * w, -g.y * w};//conj(g) * d
				const Real sw = (j % 2 == 0) ? w : -w;
				return Cplx<Real>{g.x * sw, g.y * sw};//(-1)^j * g * d
			}

			//@brief     : scatter a pair of dot products into the (fftw multi dimensional real format) fourier transform of the cross correlation
			//@param fxc : fft of cross correlation for a single pattern, slP * slP * bwP complex values ([k][n][m] with m fastest)
			//@param slP : side length of (zero padded) cross correlation cube
			//@param bwP : number of halfcomplex values along the fastest dimension (slP / 2 + 1)
			//@param k   : slice    index of dot product (0 <= k < bw)
			//@param n   : row      index of dot product (0 <= n < bw)
			//@param m   : column   index of dot product (0 <= m < bw)
			//@param v   : \sum_j FM[k][m][j] * GN[k][0][n][j]
			//@param vncU: \sum_j FM[k][m][j] * GN[k][1][n][j] (before the (-1)^(k+m) sign correction)
			//@note      : this exactly reproduces the symmetric fill in sht_xcorr.hpp Correlator::compute (assuming fxc was zero initialized)
			template <typename Real>
			EM_HD void scatterFxc(Cplx<Real> * fxc, const size_t slP, const size_t bwP, const size_t k, const size_t n, const size_t m, const Cplx<Real> v, const Cplx<Real> vncU) {
				const bool flip = ((k + m) % 2) != 0;
				const Cplx<Real> vnc = flip ? Cplx<Real>{-vncU.x, -vncU.y} : vncU;
				const Cplx<Real> vN  {-v  .x, -v  .y};
				const Cplx<Real> vncN{-vnc.x, -vnc.y};
				const bool posK  = k > 0;
				const bool posN  = n > 0;
				const bool match = 0 == (m + n) % 2;
				const size_t kN = posK ? slP - k : 0;//index of slice -k
				const size_t nN = posN ? slP - n : 0;//index of row   -n
				Cplx<Real>* pKpN = fxc + (k  * slP + n ) * bwP;//( k,  n)
				Cplx<Real>* nKpN = fxc + (kN * slP + n ) * bwP;//(-k,  n)
				Cplx<Real>* pKnN = fxc + (k  * slP + nN) * bwP;//( k, -n)
				Cplx<Real>* nKnN = fxc + (kN * slP + nN) * bwP;//(-k, -n)
				if(posK && posN) {
					pKpN[m] = v  ;
					nKnN[m] = vnc;
					nKpN[m] = match ? v   : vN  ;
					pKnN[m] = match ? vnc : vncN;
				} else {
					pKpN[m] = v;
					if     (posK) nKpN[m] = match ? v   : vN  ;
					else if(posN) pKnN[m] = match ? vnc : vncN;
				}
			}

			//@brief     : scatter a pair of dot products into one column (fixed m) of the fourier transform of the cross correlation
			//@param col : the column m of a pattern's spectrum, slP * slP complex values ([k][n] with n fastest), the layout
			//             in which the GPU runs the 2D (k, n) inverse FFTs before the columns are spread into [k][n][m]
			//@note      : writes the same values to the same (k, n) as scatterFxc does for column m (fxc[(k * slP + n) * bwP + m])
			template <typename Real>
			EM_HD void scatterCol(Cplx<Real> * col, const size_t slP, const size_t k, const size_t n, const size_t m, const Cplx<Real> v, const Cplx<Real> vncU) {
				const bool flip = ((k + m) % 2) != 0;
				const Cplx<Real> vnc = flip ? Cplx<Real>{-vncU.x, -vncU.y} : vncU;
				const Cplx<Real> vN  {-v  .x, -v  .y};
				const Cplx<Real> vncN{-vnc.x, -vnc.y};
				const bool posK  = k > 0;
				const bool posN  = n > 0;
				const bool match = 0 == (m + n) % 2;
				const size_t kN = posK ? slP - k : 0;//index of slice -k
				const size_t nN = posN ? slP - n : 0;//index of row   -n
				if(posK && posN) {
					col[k  * slP + n ] = v  ;
					col[kN * slP + nN] = vnc;
					col[kN * slP + n ] = match ? v   : vN  ;
					col[k  * slP + nN] = match ? vnc : vncN;
				} else {
					col[k * slP + n] = v;
					if     (posK) col[kN * slP + n ] = match ? v   : vN  ;
					else if(posN) col[k  * slP + nN] = match ? vnc : vncN;
				}
			}

			////////////////////////////////////////////////////////////////////////
			//                         Peak extraction                            //
			////////////////////////////////////////////////////////////////////////

			//@brief    : compute the indices of the 3x3x3 neighborhood around a vectorized index in the (half) cross correlation grid
			//@param idx: vectorized index (k * slP * slP + n * slP + m)
			//@param slP: side length of cross correlation cube
			//@param bwP: number of slices stored (slP / 2 + 1)
			//@param nh : location to write 27 vectorized indices ([k][n][m] order)
			//@note     : reproduces Correlator::extractNeighborhood<1>
			EM_HD void neighborhood(const size_t idx, const size_t slP, const size_t bwP, size_t nh[27]) {
				size_t knm[3];
				knm[0] = idx / (slP * slP);
				knm[1] = (idx - knm[0] * slP * slP) / slP;
				knm[2] = idx - knm[0] * slP * slP - knm[1] * slP;

				size_t inds[3][3];
				for(size_t i = 0; i < 3; i++) {
					inds[i][1] = knm[i];
					inds[i][0] = knm[i] == 0 ? slP - 1 : knm[i] - 1;
					inds[i][2] = knm[i] + 1 == slP ? 0 : knm[i] + 1;
				}

				//use glide plane to bring top half points to bottom half
				for(size_t i = 0; i < 3; i++) {
					if(inds[0][i] >= bwP) {
						inds[2][i] = inds[2][i] < bwP ? inds[2][i] + bwP - 1 : inds[2][i] - bwP;//glide alpha
						inds[1][i] = inds[1][i] < bwP ? inds[1][i] + bwP - 1 : inds[1][i] - bwP;//glide gamma
						inds[0][i] = slP - inds[0][i];//glide beta
					}
				}

				for(size_t k = 0; k < 3; k++) {
					for(size_t n = 0; n < 3; n++) {
						for(size_t m = 0; m < 3; m++) {
							nh[k * 9 + n * 3 + m] = inds[0][k] * slP * slP + inds[1][n] * slP + inds[2][m];
						}
					}
				}
			}

			//@brief: one period of the cross correlation grid along its fastest axis (m)
			//@note : only orders m that are multiples of the rotational symmetry nf are non zero in the spectrum, so with
			//        g = gcd(nf, slP) every non zero order (and its hermitian partner slP - m) is a multiple of g and the real
			//        grid repeats every L = slP / g points along m. One period is the real FFT of length L of the orders
			//        f = m / g, f in [0, L / 2]. The grid is stored as [k < bwP][n][t < L]; indices handed out (peak location,
			//        neighborhood) stay full grid indices [k][n][t < slP] with t < L for the location.
			struct Period {
				size_t slP, bwP;//full grid side, slices stored (slP / 2 + 1)
				size_t g      ;//gcd(nf, slP)
				size_t L      ;//period along m
				size_t LP     ;//orders of the period's real FFT (L / 2 + 1)

				EM_HD Period(const size_t side, const size_t nf) : slP(side), bwP(side / 2 + 1) {
					size_t a = nf > 0 ? nf : 1, b = side;
					while(b) {const size_t r = a % b; a = b; b = r;}
					g  = a;
					L  = side / g;
					LP = L / 2 + 1;
				}

				EM_HD size_t rows   () const {return bwP * slP;}    //rows (k, n) of the real transforms
				EM_HD size_t len    () const {return rows() * L;}   //values in one period's grid
				EM_HD size_t fullLen() const {return rows() * slP;} //values in the full grid

				//@brief : full grid index of a period grid index
				EM_HD size_t full(const size_t i) const {return (i / L) * slP + i % L;}

				//@brief : period grid index holding the value of a full grid index
				EM_HD size_t reduced(const size_t i) const {return (i / slP) * L + (i % slP) % L;}
			};

			//@brief   : comparison for arg max reductions that reproduces 'first strictly greater' semantics of a serial scan
			//@param v : candidate value
			//@param i : candidate index
			//@param bv: current best value
			//@param bi: current best index
			//@return  : true if (v, i) should replace (bv, bi)
			template <typename Real>
			EM_HD bool better(const Real v, const uint64_t i, const Real bv, const uint64_t bi) {
				return v > bv || (v == bv && i < bi);//NaN is never better
			}

			////////////////////////////////////////////////////////////////////////
			//                 Wigner (lowercase) d recursion                     //
			////////////////////////////////////////////////////////////////////////

			//@brief: parameters for on the fly wigner d^j_{k,m}(beta) and d^j_{k,m}(pi-beta) computation (see wigner::dTablePre)
			template <typename Real>
			struct WigCtx {
				Real         t0, tN;//argument for recursion coefficients for beta and pi-beta
				Real         c2, s2;//cos(beta/2), sin(beta/2)
				bool         type0 ;//true if 0 <= beta <= pi/2
				bool         nB    ;//true for negative beta
				int          bw    ;//max degree (exclusive)
				Real const * pE    ;//e_km   table (bw * bw    ) from wigner::dTablePreBuild
				Real const * pW    ;//w_jkm  table (bw * bw * bw) from wigner::dTablePreBuild
				Real const * pB    ;//b_jkm  table (bw * bw * bw) from wigner::dTablePreBuild
				bool         sym   ;//pW / pB are in the symmetric layout of symWigTable instead of the layout of dTablePreBuild

				//@brief   : initialize context for a value of cos(beta)
				//@param t : cos(beta)
				//@param nb: true/false for negative/positive beta
				EM_HD void init(const Real t, const bool nb) {
					type0 = !std::signbit(t);
					const Real tc  = Real(1) - t;
					const Real tcN = Real(1) + t;
					c2 = std::sqrt(tcN / 2);
					s2 = std::sqrt(tc  / 2);
					t0 = type0 ? tc : t  ;
					tN = type0 ? -t : tcN;
					nB = nb;
				}
			};

			//recursion coefficients (exactly as in wigner.hpp)
			template <typename Real> EM_HD Real u_jkm_0(const int64_t j, const int64_t k, const int64_t m, const Real tc) {return -tc * Real((j - 1) * j) - Real(k * m - (j - 1) * j);}
			template <typename Real> EM_HD Real u_jkm_2(const int64_t j, const int64_t k, const int64_t m, const Real t ) {return  t  * Real((j - 1) * j) - Real(k * m                );}
			template <typename Real> EM_HD Real u_km_0 (                 const int64_t k, const int64_t m, const Real tc) {return -tc * Real(k + 1) - Real(m - 1 - k);}
			template <typename Real> EM_HD Real u_km_2 (                 const int64_t k, const int64_t m, const Real t ) {return  t  * Real(k + 1) - Real(m        );}
			template <typename Real> EM_HD Real a_km   (const bool type0, const int64_t k, const int64_t m, const Real t) {
				const Real s = std::sqrt( Real( 2*k+1 ) / Real( (k+m+1) * (k-m+1) ) );
				return s * (type0 ? u_km_0<Real>(k, m, t) : u_km_2<Real>(k, m, t));
			}
			template <typename Real> EM_HD Real a_jkm_pre(const bool type0, const Real w, const int64_t j, const int64_t k, const int64_t m, const Real t) {
				return w * ( (type0 ? u_jkm_0<Real>(j, k, m, t) : u_jkm_2<Real>(j, k, m, t)) * Real(2*j-1) );
			}

			//@brief    : copy a w_jkm or b_jkm table from the layout of wigner::dTablePreBuild (src[k][m][j], k >= m) to
			//            the symmetric layout dst[j][a][b] = src[max(a,b)][min(a,b)][j]
			//@param bw : bandwidth
			//@param src: table from dTablePreBuild (bw^3)
			//@param dst: symmetric table (bw^3)
			//@note     : on the GPU, neighboring threads of the refinement handle neighboring orders b at the same degree j,
			//            so in this layout their table reads are contiguous (one memory transaction per warp instead of one per thread)
			template <typename Real>
			void symWigTable(const size_t bw, Real const * src, Real * dst) {
				for(size_t j = 0; j < bw; j++) {
					for(size_t a = 0; a < bw; a++) {
						for(size_t b = 0; b < bw; b++) {
							const size_t k = a >= b ? a : b;
							const size_t m = a >= b ? b : a;
							dst[(j * bw + a) * bw + b] = src[(k * bw + m) * bw + j];
						}
					}
				}
			}

			//@brief: sequential generator of table[a][b][j] (for beta and pi - beta) as written by wigner::dTablePre, j = max(a,b), max(a,b)+1, ...
			template <typename Real>
			struct WigSeq {
				int  k, m;//recursion orders (k >= m)
				int  a, b;//orders as passed to init (for the symmetric table layout)
				int  j   ;//current degree
				Real sgn ;//sign to apply to recursion values
				Real d1, d2  ;//d^{j}_{k,m}, d^{j-1}_{k,m} for beta
				Real d1N, d2N;//same for pi - beta

				//@brief  : start the sequence at j = max(a,b)
				//@param a: first  order in table
				//@param b: second order in table
				//@param c: wigner context
				EM_HD void init(const int a, const int b, const WigCtx<Real>& c) {
					k = a >= b ? a : b;
					m = a >= b ? b : a;
					this->a = a;
					this->b = b;
					j = k;
					//dTablePre writes table[k][m] = d * sign and table[m][k] = d * signN with sign/signN swapped for negative beta
					const Real sKM = 1;
					const Real sMK = (k - m) % 2 == 0 ? Real(1) : Real(-1);
					const bool isKM = a >= b;
					sgn = isKM ? (c.nB ? sMK : sKM) : (c.nB ? sKM : sMK);
					const Real ekm = c.pE[k * c.bw + m];
					const Real cn  = std::pow(c.c2, Real(k+m));
					const Real sn  = std::pow(c.s2, Real(k-m));
					const Real cnN = std::pow(c.s2, Real(k+m));
					const Real snN = std::pow(c.c2, Real(k-m));
					d1  = cn  * sn  * ekm;
					d1N = cnN * snN * ekm;
					d2 = d2N = 0;
				}

				//@brief  : advance to j + 1
				//@param c: wigner context
				EM_HD void next(const WigCtx<Real>& c) {
					const int jn = j + 1;
					Real v, vN;
					if(jn == k + 1) {
						v  = d1  * a_km<Real>( c.type0, k, m, c.t0);
						vN = d1N * a_km<Real>(!c.type0, k, m, c.tN);
					} else {
						const size_t idx = c.sym ? ((size_t)jn * c.bw + a) * c.bw + b : (size_t)k * c.bw * c.bw + (size_t)m * c.bw + jn;
						const Real w = c.pW[idx];
						const Real b = c.pB[idx];
						v  = a_jkm_pre<Real>( c.type0, w, jn, k, m, c.t0) * d1  - b * d2 ;
						vN = a_jkm_pre<Real>(!c.type0, w, jn, k, m, c.tN) * d1N - b * d2N;
					}
					d2  = d1 ; d1  = v ;
					d2N = d1N; d1N = vN;
					j = jn;
				}

				//@brief   : advance to degree jt (no op if already there)
				EM_HD void advance(const int jt, const WigCtx<Real>& c) {while(j < jt) next(c);}

				EM_HD Real p() const {return d1  * sgn;}//table[a][b][j] for beta
				EM_HD Real n() const {return d1N * sgn;}//table[a][b][j] for pi - beta
			};

			////////////////////////////////////////////////////////////////////////
			//               Real space correlation and derivatives               //
			////////////////////////////////////////////////////////////////////////

			//@brief: per evaluation constants for Correlator::derivatives
			template <typename Real>
			struct EvalCtx {
				WigCtx<Real> wig ;
				Real alpha, gamma;//first and third euler angles
				Real t, csc      ;//cos(beta), csc(beta) (signed)
				int  bw          ;//bandwidth
				int  nf          ;//rotational symmetry of first function
				bool mir         ;//mirror plane in first function
				bool der         ;//compute derivatives

				//@brief    : build context for a rotation (beta handling identical to Correlator::derivatives)
				//@param sym: pW / pB are in the layout of symWigTable
				EM_HD void init(Real const * eu, const int b, const int fNf, const bool fMr, const bool d, Real const * pE, Real const * pW, Real const * pB, const bool sym = false) {
					const Real pi  = Consts<Real>::pi();
					const Real pi2 = pi * 2;
					Real beta = std::fmod(eu[1], pi2);
					if(beta > pi) beta -= pi2;
					else if(beta < -pi) beta += pi2;
					alpha = eu[0];
					gamma = eu[2];
					t = std::cos(beta);
					const bool nB = std::signbit(beta);
					csc = Real(1) / std::sqrt(Real(1) - t * t) * (nB ? -1 : 1);
					bw  = b;
					nf  = fNf;
					mir = fMr;
					der = d;
					wig.init(t, nB);
					wig.bw = b;
					wig.pE = pE;
					wig.pW = pW;
					wig.pB = pB;
					wig.sym = sym;
				}

				//@brief : number of (m,n) pairs to accumulate
				EM_HD int numPairs() const {return ((bw + nf - 1) / nf) * bw;}

				//@brief  : first degree j of a pair's sum (bw if the pair has no terms)
				//@param q: pair index in [0, numPairs())
				EM_HD int pairStart(const int q) const {
					const int m = (q / bw) * nf;
					const int n =  q % bw;
					int start = m > n ? m : n;
					if(mir && (start + m) % 2 != 0) ++start;
					return start < bw ? start : bw;
				}
			};

			//@brief    : accumulate the contributions of a single (m,n) order pair to the cross correlation (and derivatives)
			//@param c  : evaluation context
			//@param q  : pair index in [0, c.numPairs())
			//@param flm: harmonics of first  function (\hat{f}^j_m at m * bw + j)
			//@param gln: harmonics of second function (\hat{g}^j_n at n * bw + j)
			//@param wrk: accumulator {correlation, jacobian (3), hessian (00, 11, 22, 01, 12, 20)}
			//@param jA : degree to align the loop over j to, or -1 (the GPU passes the smallest start of the warp so that all
			//            threads of a warp are at the same j and read neighboring table entries; threads skip degrees before
			//            their own start, so every thread does exactly the same arithmetic as with jA = -1)
			//@note     : mathematically identical to the body of the m/n loops in Correlator::derivatives
			template <typename Real>
			EM_HD void accumulatePair(const EvalCtx<Real>& c, const int q, Cplx<Real> const * flm, Cplx<Real> const * gln, Real wrk[10], const int jA = -1) {
				const int m = (q / c.bw) * c.nf;
				const int n =  q % c.bw;
				const int bw = c.bw;

				//exp(I m alpha) and exp(I n gamma)
				const Cplx<Real> eA{std::cos(c.alpha * m), std::sin(c.alpha * m)};
				const Cplx<Real> eG{std::cos(c.gamma * n), std::sin(c.gamma * n)};
				Cplx<Real> agP, agN;
				conjMult(eA, eG, agP, agN);
				const Real sign = (n+m)%2 == 0 ? 1 : -1;
				const Real sn   = n%2 == 0 ? 1 : -1;
				agP = scale(agP, sign);
				agN = scale(agN, sign * sn);

				int start = m > n ? m : n;
				if(c.mir && (start + m) % 2 != 0) ++start;
				const int dJ = c.mir ? 2 : 1;
				if(start >= bw) return;
				int j0 = start;//first degree of the loop (degrees below start are skipped)
				if(jA >= 0 && jA < start) {
					j0 = jA;
					if((start - j0) % dJ != 0) ++j0;//same parity as start with a mirror
				}

				//wigner d sequences for (m,n), (m+1,n), (m+2,n)
				WigSeq<Real> s0, s1, s2;
				s0.init(m, n, c.wig);
				const bool h1 = c.der && m + 1 < bw;
				const bool h2 = c.der && m + 2 < bw;
				if(h1) s1.init(m + 1, n, c.wig);
				if(h2) s2.init(m + 2, n, c.wig);

				//multiplicity of +m,+n and +m,-n terms
				const Real wC = Real(1) + ((m > 0 && n > 0) ? Real(1) : Real(0));
				const Real wP = (n > 0 ? Real(1) : Real(0)) + (m > 0 ? Real(1) : Real(0));

				if(c.der) {
					const Real t   = c.t;
					const Real csc = c.csc;
					const int mm = m * m;
					const int mn = m * n;
					const int nn = n * n;
					const Real coef2_0a  =   t * t * mm + (nn - m)             ;
					const Real coef2_0b  =   t * n * (1 - 2 * m)               ;
					const Real coef2_1a  =   t *     (1 + 2 * m)               ;
					const Real coef1_0PP = ( t * m      - n       ) * csc      ;
					const Real coef1_0PN = ( t * m      + n       ) * csc      ;
					const Real coef2_0PP = (coef2_0a    + coef2_0b) * csc * csc;
					const Real coef2_0PN = (coef2_0a    - coef2_0b) * csc * csc;
					const Real coef2_1PP = (coef2_1a    - 2 * n   ) * csc      ;
					const Real coef2_1PN = (coef2_1a    + 2 * n   ) * csc      ;

					for(int j = j0; j < bw; j += dJ) {
						if(j < start) continue;
						s0.advance(j, c.wig);
						const Real d0P = s0.p();
						const Real d0N = s0.n();
						Real d0P_1 = 0, d0N_1 = 0, d0P_2 = 0, d0N_2 = 0;
						if(m < j) {//m + 1 < bw is implied
							s1.advance(j, c.wig);
							d0P_1 = s1.p();
							d0N_1 = s1.n();
						}
						if(m + 1 < j) {
							s2.advance(j, c.wig);
							d0P_2 = s2.p();
							d0N_2 = s2.n();
						}

						const int  jm      = j - m;
						const Real rjm     =               std::sqrt( Real( (jm    ) * (j + m + 1) ) );
						const Real coef2_2 = 0 == jm ? 0 : std::sqrt( Real( (jm - 1) * (j + m + 2) ) ) * rjm;
						const Real d1P = d0P * coef1_0PP - d0P_1 * rjm                              ;
						const Real d1N = d0N * coef1_0PN + d0N_1 * rjm                              ;
						const Real d2P = d0P * coef2_0PP - d0P_1 * rjm * coef2_1PP + d0P_2 * coef2_2;
						const Real d2N = d0N * coef2_0PN + d0N_1 * rjm * coef2_1PN + d0N_2 * coef2_2;

						Cplx<Real> vp, vc;
						conjMult(flm[m * bw + j], gln[n * bw + j], vp, vc);
						if((j+m)%2 != 0) vp = Cplx<Real>{-vp.x, -vp.y};

						const Cplx<Real> vcPP  = cmul(vc, agP);
						const Cplx<Real> vcPP0 = scale(vcPP, d0P);
						const Cplx<Real> vcPP1 = scale(vcPP, d1P);
						const Cplx<Real> vpPN  = cmul(vp, agN);
						const Cplx<Real> vpPN0 = scale(vpPN, d0N);
						const Cplx<Real> vpPN1 = scale(vpPN, d1N);

						const Real xc[10] = {
							vcPP0.x,
							vcPP0.y * -m , vcPP1.x      , vcPP0.y * -n ,
							vcPP0.x * -mm, vcPP .x * d2P, vcPP0.x * -nn,
							vcPP1.y * -m , vcPP1.y * -n , vcPP0.x * -mn
						};
						const Real xp[10] = {
							vpPN0.x,
							vpPN0.y * -m , vpPN1.x      , vpPN0.y *  n ,
							vpPN0.x * -mm, vpPN .x * d2N, vpPN0.x * -nn,
							vpPN1.y * -m , vpPN1.y *  n , vpPN0.x *  mn
						};
						#ifdef __CUDA_ARCH__
						#pragma unroll
						#endif
						for(int i = 0; i < 10; i++) wrk[i] += xc[i] * wC + xp[i] * wP;
					}
				} else {
					for(int j = j0; j < bw; j += dJ) {
						if(j < start) continue;
						s0.advance(j, c.wig);
						const Real d0P = s0.p();
						const Real d0N = s0.n();
						Cplx<Real> vp, vc;
						conjMult(flm[m * bw + j], gln[n * bw + j], vp, vc);
						if((j+m)%2 != 0) vp = Cplx<Real>{-vp.x, -vp.y};
						const Real vcPP0 = vc.x * agP.x - vc.y * agP.y;
						const Real vpPN0 = vp.x * agN.x - vp.y * agN.y;
						wrk[0] += (vcPP0 * d0P) * wC + (vpPN0 * d0N) * wP;
					}
				}
			}

			//@brief    : convert accumulator to jacobian and hessian (same as end of Correlator::derivatives)
			template <typename Real>
			EM_HD void unpack(Real const wrk[10], Real jac[3], Real hes[9]) {
				jac[0] = wrk[1]; jac[1] = wrk[2]; jac[2] = wrk[3];
				hes[0] = wrk[4+0]; hes[1] = wrk[4+3]; hes[2] = wrk[4+5];
				                   hes[4] = wrk[4+1]; hes[5] = wrk[4+4];
				                                      hes[8] = wrk[4+2];
				hes[3] = hes[1];
				hes[6] = hes[2]; hes[7] = hes[5];
			}

			////////////////////////////////////////////////////////////////////////
			//                       Newton's method update                       //
			////////////////////////////////////////////////////////////////////////

			//@brief  : 3x3 cholesky solve with the same failure conditions as solve::cholesky in util/linalg.hpp
			//@param a: matrix (row major, subdiagonal overwritten)
			//@param x: location to write solution
			//@param b: right hand side
			//@return : false if the decomposition failed (where solve::cholesky would throw)
			template <typename Real>
			EM_HD bool cholesky3(Real a[9], Real x[3], Real const b[3]) {
				const size_t n = 3;
				Real d[3];
				const bool neg = std::signbit(a[0]);
				for(size_t i = 0; i < n; i++) {
					if(std::signbit(a[n * i + i]) != neg) return false;
					for(size_t j = i; j < n; j++) {
						Real sum = neg ? -a[n * i + j] : a[n * i + j];
						for(size_t k = 0; k < i; k++) sum -= a[i * n + k] * a[j * n + k];
						if(i == j) {
							if(sum < Consts<Real>::eps()) return false;
							d[i] = std::sqrt(sum);
						} else {
							a[j * n + i] = sum / d[i];
						}
					}
				}
				for(size_t i = 0; i < n; i++) {
					Real ip = 0;
					for(size_t k = 0; k < i; k++) ip = ip + x[k] * a[i * n + k];
					x[i] = (b[i] - ip) / d[i];
				}
				for(size_t i = n-1; i < n; i--) {
					for(size_t j = n-1; j != i; --j) x[i] -= a[j * n + i] * x[j];
					x[i] /= d[i];
				}
				if(neg) for(size_t i = 0; i < n; i++) x[i] = -x[i];
				return true;
			}

			//@brief: status of a newton refinement
			enum NewtonStatus : int {Active = 0, Converged = 1, Failed = 2};

			//@brief: state of a single newton refinement (Correlator::refinePeak)
			template <typename Real>
			struct NewtonState {
				Real eu [3] ;//current orientation
				Real eu0[3] ;//initial orientation
				Real prevMag2;//previous step size^2
				Real peak   ;//cross correlation at last evaluation
				int  status ;//NewtonStatus
				int  iter   ;//current iteration (1 based)

				//@brief    : initialize a refinement
				//@param e  : initial orientation (ZYZ euler angles)
				//@param slP: side length of cross correlation grid
				EM_HD void init(Real const * e, const size_t slP) {
					for(int i = 0; i < 3; i++) eu[i] = eu0[i] = e[i];
					prevMag2 = Consts<Real>::pi() * 2 * 3 / Real(slP);
					peak = 0;
					status = Active;
					iter = 1;
				}

				//@brief     : apply a single newton iteration (mirrors the body of the loop in Correlator::refinePeak)
				//@param wrk : accumulator from derivatives at eu
				//@param slP : side length of cross correlation grid
				//@param eps : convergence criterion in fractional pixels
				//@param maxI: maximum number of iterations
				EM_HD void update(Real const wrk[10], const size_t slP, const Real eps, const int maxI = 15) {
					if(Active != status) return;
					const Real absEps = eps * Consts<Real>::pi() * 2 / Real(slP);
					const Real euEps  = std::sqrt(Consts<Real>::eps());
					Real jac[3], hes[9], step[3];
					unpack(wrk, jac, hes);
					peak = wrk[0];

					bool ok = !std::isnan(hes[4]);
					if(ok) ok = cholesky3(hes, step, jac);
					if(ok) {
						const Real mag2 = step[0]*step[0] + step[1]*step[1] + step[2]*step[2];
						if(mag2 > prevMag2) ok = false;
						else prevMag2 = mag2;
					}
					if(!ok) {
						if(std::isnan(hes[4])) {
							step[0] = jac[0] / hes[0];
							step[1] = 0;
							step[2] = 0;
						} else {
							const Real det = hes[0] * hes[4] - hes[1] * hes[1];
							if(det < euEps) {status = Failed; return;}
							step[0] = (jac[0] * hes[4] - jac[1] * hes[1]) / det;
							step[1] = (jac[1] * hes[0] - jac[0] * hes[1]) / det;
							step[2] = 0;
						}
					}

					for(int i = 0; i < 3; i++) eu[i] -= step[i];
					//same semantics as *std::max_element(|step|) (including NaN handling)
					Real maxStep = std::fabs(step[0]);
					for(int i = 1; i < 3; i++) {
						const Real s = std::fabs(step[i]);
						if(maxStep < s) maxStep = s;
					}
					if(maxStep < absEps) {status = Converged; return;}
					if(iter == maxI) {status = Failed; return;}
					++iter;
				}
			};

			//@brief     : compute the normalization denominator (NormalizedCorrelator::Constants::denominator)
			//@param mrf : correlation of mask with reference
			//@param mrf2: correlation of mask with reference^2
			//@param mlm0: real part of \hat{m}^0_0
			template <typename Real>
			EM_HD Real denominator(const Real mrf, const Real mrf2, const Real mlm0) {
				const Real s2m = mlm0 * std::sqrt(Consts<Real>::pi() * Real(4));
				const Real fWbar = mrf / s2m;
				return std::sqrt(mrf2 - Real(2) * fWbar * mrf + fWbar * fWbar * s2m);
			}

		}//math

	}//gpu

}//emsphinx

#endif//_EMSPHINX_GPU_XCORR_MATH_H_
