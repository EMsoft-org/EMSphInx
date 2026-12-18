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

#ifndef _EBSD_NLPAR_H_
#define _EBSD_NLPAR_H_

//Neighbor pattern averaging of EBSD scans before indexing:
//  NPAR : each pattern is replaced by the mean of the patterns in a (2r+1) x (2r+1) window around it
//         (Wright et al., Ultramicroscopy 159 (2015) 81-94)
//  NLPAR: non-local weighted mean over a (2r+1) x (2r+1) search window, with weights from the noise normalized
//         similarity of the patterns, so patterns from other grains get (almost) no weight and boundaries stay sharp
//         (Brewick, Rowenhorst & Wright, Ultramicroscopy 200 (2019) 50-61)
//
//NLPAR details (per pattern i, n pixels):
//  noise      : sigma_i^2 = min over the 8 nearest neighbors j of |p_i - p_j|^2 / (2n)
//  distance   : d_ij = (|p_i - p_j|^2 - n s^2) / (s^2 sqrt(2n)), s^2 = sigma_i^2 + sigma_j^2
//               (~N(0,1) when p_i and p_j are noisy observations of the same pattern)
//  weight     : w_ij = exp(-max(d_ij, 0) / lambda^2), w_ii = 1
//  result     : sum_j w_ij p_j / sum_j w_ij
//
//The averaged scan is written as an EDAX .up2 file (16 bit) that IndexEBSD then indexes like any other pattern file.

#include <algorithm>
#include <atomic>
#include <iomanip>
#include <memory>
#include <mutex>
#include <ostream>
#include <streambuf>
#include <sstream>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "modality/ebsd/pattern.hpp"

namespace emsphinx {

	namespace ebsd {

		struct PatternAverage {
			enum class Mode {None, NPAR, NLPAR};
			Mode   mode   = Mode::None;
			int    radius = 1  ;//window half width: 1 -> 3x3 (NPAR default), 3 -> 7x7 (NLPAR default)
			double lambda = 0.7;//NLPAR smoothing parameter (larger -> more averaging)

			//@brief : name for printing / file names
			std::string name() const {return Mode::NPAR == mode ? "npar" : (Mode::NLPAR == mode ? "nlpar" : "none");}

			//@brief       : average the patterns of a scan and write the result as a .up2 file
			//@param pat   : patterns to average (all scan points, row major)
			//@param scanW : scan width  in points
			//@param scanH : scan height in points
			//@param mask  : [optional] only average points where mask != 0 (others are copied), empty for all
			//@param out   : name of .up2 file to write
			//@param thr   : number of threads to use
			//@param log   : [optional] progress / info messages
			void run(PatternFile& pat, const size_t scanW, const size_t scanH, std::vector<char> const& mask, const std::string out, const size_t thr, std::function<void(const std::string&)> log = nullptr) const;

			//@brief       : average the patterns of a scan and keep the result in memory (no file is written)
			//@param ...   : as for run
			//@return      : the averaged patterns (16 bit, scanW * scanH of them), ready to index
			std::shared_ptr<PatternFile> runInMemory(PatternFile& pat, const size_t scanW, const size_t scanH, std::vector<char> const& mask, const size_t thr, std::function<void(const std::string&)> log = nullptr) const;

		private:
			//@brief     : load and average the patterns, writing them (16 bit, scan order) to a stream
			//@param flip: vertically flip the output patterns
			//@return    : mean total neighbor weight per pattern
			double average(PatternFile& pat, const size_t scanW, const size_t scanH, std::vector<char> const& mask, std::ostream& os, const bool flip, const size_t thr, std::function<void(const std::string&)> log) const;
		};

		namespace detail {
			//@brief: squared euclidean distance between two patterns
			template <typename T>
			inline double dist2(T const * a, T const * b, const size_t n) {
				double s = 0;
				for(size_t i = 0; i < n; i++) {
					const double d = double(a[i]) - double(b[i]);
					s += d * d;
				}
				return s;
			}

			//@brief: run a function for every scan row on a set of threads
			inline void parallelRows(const size_t rows, const size_t thr, std::function<void(size_t)> func) {
				std::atomic<size_t> next(0);
				std::vector<std::thread> pool;
				for(size_t t = 0; t < std::max<size_t>(1, thr); t++) pool.emplace_back([&](){for(size_t y = next++; y < rows; y = next++) func(y);});
				for(std::thread& t : pool) t.join();
			}

			//@brief: averaging for a given pixel type (see PatternAverage::run)
			template <typename T>
			void averagePatterns(const PatternAverage& opt, T const * raw, const size_t w, const size_t h, const size_t scanW, const size_t scanH, std::vector<char> const& mask, const bool flip, const float off, const float scl, std::ostream& os, const size_t thr, double& wMean) {
				const size_t n = w * h;
				const size_t num = scanW * scanH;
				const bool nl = PatternAverage::Mode::NLPAR == opt.mode;
				const int r = opt.radius;

				//NLPAR noise estimate (sigma^2 per pattern) from the 8 nearest neighbors
				std::vector<double> sig2(num, 0);
				if(nl) {
					parallelRows(scanH, thr, [&](const size_t y) {
						for(size_t x = 0; x < scanW; x++) {
							const size_t i = y * scanW + x;
							double best = std::numeric_limits<double>::max();
							for(int dy = -1; dy <= 1; dy++) {
								for(int dx = -1; dx <= 1; dx++) {
									if(0 == dx && 0 == dy) continue;
									const long jx = (long)x + dx, jy = (long)y + dy;
									if(jx < 0 || jy < 0 || jx >= (long)scanW || jy >= (long)scanH) continue;
									best = std::min(best, dist2(raw + i * n, raw + (jy * scanW + jx) * n, n));
								}
							}
							sig2[i] = best == std::numeric_limits<double>::max() ? 0 : best / (2 * n);
						}
					});
				}

				//average rows in parallel, write them in order
				std::vector< std::vector<uint16_t> > rows(scanH);
				std::vector<char> done(scanH, 0);
				std::mutex mut;
				size_t written = 0;
				double wSum = 0;
				size_t wCnt = 0;
				const double sq2n = std::sqrt(2.0 * n);
				const double lam2 = opt.lambda * opt.lambda;
				parallelRows(scanH, thr, [&](const size_t y) {
					std::vector<uint16_t> row(scanW * n);
					std::vector<double> acc(n);
					double rowW = 0;
					size_t rowC = 0;
					for(size_t x = 0; x < scanW; x++) {
						const size_t i = y * scanW + x;
						T const * pi = raw + i * n;
						if(!mask.empty() && 0 == mask[i]) {
							for(size_t k = 0; k < n; k++) acc[k] = pi[k];
						} else {
							std::fill(acc.begin(), acc.end(), 0.0);
							double wTot = 0;
							for(int dy = -r; dy <= r; dy++) {
								for(int dx = -r; dx <= r; dx++) {
									const long jx = (long)x + dx, jy = (long)y + dy;
									if(jx < 0 || jy < 0 || jx >= (long)scanW || jy >= (long)scanH) continue;
									const size_t j = jy * scanW + jx;
									T const * pj = raw + j * n;
									double wij = 1;
									if(nl && j != i) {
										const double s2 = sig2[i] + sig2[j];
										const double d2 = dist2(pi, pj, n);
										if(s2 > 0) {
											const double d = (d2 - n * s2) / (s2 * sq2n);
											wij = std::exp(-std::max(d, 0.0) / lam2);
										} else {
											wij = d2 > 0 ? 0 : 1;
										}
										if(wij < 1e-6) continue;
									}
									for(size_t k = 0; k < n; k++) acc[k] += wij * pj[k];
									wTot += wij;
								}
							}
							for(size_t k = 0; k < n; k++) acc[k] /= wTot;
							rowW += wTot;
							++rowC;
						}
						uint16_t * po = row.data() + x * n;
						for(size_t rr = 0; rr < h; rr++) {
							const size_t rIn = flip ? h - 1 - rr : rr;
							for(size_t c = 0; c < w; c++) {
								const double v = (acc[rIn * w + c] - off) * scl;
								po[rr * w + c] = (uint16_t)std::max(0.0, std::min(65535.0, std::round(v)));
							}
						}
					}

					std::lock_guard<std::mutex> lock(mut);
					wSum += rowW;
					wCnt += rowC;
					rows[y].swap(row);
					done[y] = 1;
					while(written < scanH && done[written]) {
						os.write((char const*)rows[written].data(), rows[written].size() * sizeof(uint16_t));
						std::vector<uint16_t>().swap(rows[written]);
						++written;
					}
				});
				wMean = wCnt > 0 ? wSum / wCnt : 0;
			}
		}

		inline double PatternAverage::average(PatternFile& pat, const size_t scanW, const size_t scanH, std::vector<char> const& mask, std::ostream& os, const bool flip, const size_t thr, std::function<void(const std::string&)> log) const {
			if(radius < 1) throw std::runtime_error("pattern averaging radius must be at least 1");
			if(Mode::NLPAR == mode && !(lambda > 0)) throw std::runtime_error("NLPAR lambda must be positive");
			const size_t num = scanW * scanH;
			if(pat.numPat() < num) throw std::runtime_error("pattern file has fewer patterns (" + std::to_string(pat.numPat()) + ") than scan points (" + std::to_string(num) + ")");
			if(!mask.empty() && mask.size() != num) throw std::runtime_error("mask size doesn't match scan");
			const size_t w = pat.width(), h = pat.height();
			const size_t byt = pat.imBytes();
			const double memGB = double(num) * byt / (1024.0 * 1024.0 * 1024.0);
			if(log) {
				std::ostringstream ss;
				ss << "averaging " << num << " patterns with " << name() << " (window " << 2 * radius + 1 << "x" << 2 * radius + 1;
				if(Mode::NLPAR == mode) ss << ", lambda " << lambda;
				ss << ", " << std::setprecision(3) << memGB << " GB of patterns held in memory)";
				log(ss.str());
			}

			//load all patterns (the extraction order of some formats isn't sequential)
			std::vector<char> raw(num * byt);
			{
				const size_t chunk = 256;
				std::vector<char> buf(chunk * byt);
				size_t got = 0;
				while(got < pat.numPat()) {
					const std::vector<size_t> idx = pat.extract(buf.data(), chunk);
					if(idx.empty()) break;
					for(size_t k = 0; k < idx.size(); k++) {
						if(idx[k] < num) std::copy(buf.data() + k * byt, buf.data() + (k + 1) * byt, raw.data() + idx[k] * byt);
					}
					got += idx.size();
				}
				if(got < num) throw std::runtime_error("couldn't read all patterns for averaging");
			}

			double wMean = 0;
			switch(pat.pixelType()) {
				case ImageSource::Bits::U8 : detail::averagePatterns(*this, (uint8_t  const*)raw.data(), w, h, scanW, scanH, mask, flip, 0, 256, os, thr, wMean); break;//x256 keeps the extra precision from averaging
				case ImageSource::Bits::U16: detail::averagePatterns(*this, (uint16_t const*)raw.data(), w, h, scanW, scanH, mask, flip, 0, 1  , os, thr, wMean); break;
				case ImageSource::Bits::F32: {
					float const * f = (float const*)raw.data();
					const auto mm = std::minmax_element(f, f + num * w * h);
					const float scl = *mm.second > *mm.first ? 65535.0f / (*mm.second - *mm.first) : 1.0f;
					detail::averagePatterns(*this, f, w, h, scanW, scanH, mask, flip, *mm.first, scl, os, thr, wMean);
				} break;
				default: throw std::runtime_error("unsupported pattern pixel type for averaging");
			}
			if(log && pat.numPat() > num) log("note: " + std::to_string(pat.numPat() - num) + " patterns after the scan were not copied");
			return wMean;
		}

		namespace detail {
			//@brief: averaged patterns held in memory
			class MemoryPatternFile : public BufferedPatternFile {
				public:
					MemoryPatternFile(const size_t w, const size_t h, const size_t n, const bool flip) {
						setShape(w, h, ImageSource::Bits::U16);
						setNum(n);
						flp = flip;
						idx = 0;
						allocate();
					}
			};

			//@brief: stream buffer writing into a fixed block of memory
			struct SpanBuf : public std::streambuf {
				SpanBuf(char * p, const size_t n) {setp(p, p + n);}
			};
		}

		inline void PatternAverage::run(PatternFile& pat, const size_t scanW, const size_t scanH, std::vector<char> const& mask, const std::string out, const size_t thr, std::function<void(const std::string&)> log) const {
			if(Mode::None == mode) return;
			//output: EDAX .up2 (version 1 header: version, width, height, data offset)
			std::ofstream os(out, std::ios::out | std::ios::binary);
			if(!os) throw std::runtime_error("couldn't create " + out);
			const int32_t hdr[4] = {1, (int32_t)pat.width(), (int32_t)pat.height(), 16};
			os.write((char const*)hdr, sizeof(hdr));
			const double wMean = average(pat, scanW, scanH, mask, os, !pat.flipY(), thr, log);//.up2 files are read as flipped, so flip patterns from files that aren't
			if(!os) throw std::runtime_error("failed writing " + out + " (is the disk or your quota full?)");
			if(log) {
				std::ostringstream ss;
				ss << "wrote " << out << " (mean total neighbor weight per pattern: " << std::setprecision(3) << wMean << " of " << (2 * radius + 1) * (2 * radius + 1) << ")";
				log(ss.str());
			}
		}

		inline std::shared_ptr<PatternFile> PatternAverage::runInMemory(PatternFile& pat, const size_t scanW, const size_t scanH, std::vector<char> const& mask, const size_t thr, std::function<void(const std::string&)> log) const {
			if(Mode::None == mode) throw std::runtime_error("no pattern averaging selected");
			std::shared_ptr<detail::MemoryPatternFile> res = std::make_shared<detail::MemoryPatternFile>(pat.width(), pat.height(), scanW * scanH, pat.flipY());
			const size_t bytes = res->imBytes() * res->numPat();
			detail::SpanBuf sb(res->data(), bytes);
			std::ostream os(&sb);
			const double wMean = average(pat, scanW, scanH, mask, os, false, thr, log);//same orientation as the input
			if(!os) throw std::runtime_error("averaged patterns didn't fit their buffer");
			if(log) {
				std::ostringstream ss;
				ss << "averaged patterns kept in memory (" << std::setprecision(3) << bytes / (1024.0 * 1024.0 * 1024.0) << " GB, no file written; mean total neighbor weight per pattern: " << wMean << " of " << (2 * radius + 1) * (2 * radius + 1) << ")";
				log(ss.str());
			}
			return res;
		}

	}//ebsd

}//emsphinx

#endif//_EBSD_NLPAR_H_
