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

#ifndef _EMSPHINX_GPU_INDEXER_H_
#define _EMSPHINX_GPU_INDEXER_H_

//Batched GPU indexing built on top of the CPU Indexer:
//  - CPU worker threads do image processing, back projection, and the forward SHT (Indexer::computeSpectra)
//  - a pool of GPU engines (several per device for overlap) does correlation, peak finding, and refinement
//  - results are assembled with exactly the same ordering logic as Indexer::indexImage

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <iomanip>
#include <ostream>
#include <mutex>
#include <stdexcept>
#include <vector>
#include <memory>
#include <string>

#include "idx/indexer.hpp"
#include "gpu/xcorr_gpu.hpp"
#include "gpu/host.hpp"

namespace emsphinx {

	namespace gpu {

		//@brief: user options for GPU indexing
		struct Options {
			std::vector<int> devices  ;//CUDA device ordinals to use (empty for all visible devices)
			size_t           perDevice;//engines (streams + work space) per device
			size_t           batch    ;//maximum patterns per GPU batch (0 to choose automatically)
			bool             lowPrec  ;//mixed precision: single precision cross correlation grid, double precision tables + refinement
			Options() : perDevice(2), batch(0), lowPrec(false) {}
		};

		//@brief    : extract the reference data needed by the GPU from a CPU indexer
		//@param idx: indexer to extract phases from
		//@return   : phase descriptions
		template <typename Real>
		std::vector< PhaseSpec<Real> > phaseSpecs(const Indexer<Real>& idx) {
			const size_t bw = idx.mBw;
			std::vector< PhaseSpec<Real> > specs;
			for(const std::unique_ptr< sphere::PhaseCorrelator<Real> >& pc : idx.xc) {
				PhaseSpec<Real> s;
				if(sphere::NormalizedCorrelator<Real> const * nc = dynamic_cast<sphere::NormalizedCorrelator<Real> const *>(pc.get())) {
					s.flm .assign(nc->ncLut->flm .begin(), nc->ncLut->flm .begin() + bw * bw);
					s.flm2.assign(nc->ncLut->flm2.begin(), nc->ncLut->flm2.begin() + bw * bw);
					s.mlm .assign(nc->ncLut->mlm .begin(), nc->ncLut->mlm .begin() + bw * bw);
					s.rDen = nc->ncLut->rDen;
					s.mirror     = nc->ncLut->mr;
					s.nFold      = nc->ncLut->nf;
					s.normalized = true;
				} else if(sphere::UnNormalizedCorrelator<Real> const * uc = dynamic_cast<sphere::UnNormalizedCorrelator<Real> const *>(pc.get())) {
					s.flm.assign(uc->flm->begin(), uc->flm->begin() + bw * bw);
					s.mirror     = uc->fMr;
					s.nFold      = uc->fNf;
					s.normalized = false;
				} else {
					throw std::runtime_error("unsupported correlator type for GPU indexing");
				}
				specs.push_back(std::move(s));
			}
			return specs;
		}

		//@brief: thread safe pool of GPU engines
		template <typename Real>
		class EnginePool {
			std::vector< std::unique_ptr< Engine<Real> > > eng ;//engines
			std::vector< char >                            busy;//is engine i leased
			std::mutex                                     mut ;
			std::condition_variable                        cv  ;
			size_t                                         maxB;//smallest batch size of any engine
			size_t                                         nDev;//number of devices

			public:
				//@brief: RAII lease of an engine
				class Lease {
					EnginePool* pool;
					size_t      idx ;
					public:
						Lease(EnginePool* p, const size_t i) : pool(p), idx(i) {}
						Lease(Lease&& o) : pool(o.pool), idx(o.idx) {o.pool = nullptr;}
						Lease(const Lease&) = delete;
						~Lease() {if(pool) pool->release(idx);}
						Engine<Real>* operator->() const {return pool->eng[idx].get();}
						Engine<Real>& operator* () const {return *pool->eng[idx];}
				};

				//@brief    : build engines on each requested device
				//@param idx: prototype CPU indexer (phases are extracted from its correlators)
				//@param opt: GPU options
				EnginePool(const Indexer<Real>& idx, Options opt) : maxB(0) {
					const int n = deviceCount();
					if(n < 1) throw std::runtime_error("no CUDA capable devices found");
					if(opt.devices.empty()) for(int i = 0; i < n; i++) opt.devices.push_back(i);
					for(const int d : opt.devices) if(d < 0 || d >= n) throw std::runtime_error("invalid CUDA device " + std::to_string(d));
					if(0 == opt.perDevice) opt.perDevice = 1;
					nDev = opt.devices.size();

					const Tables<Real> tbl = buildTables<Real>(idx.mBw);
					const std::vector< PhaseSpec<Real> > specs = phaseSpecs(idx);
					std::vector< std::shared_ptr< DeviceData<Real> > > data;
					for(const int d : opt.devices) data.push_back(makeDeviceData<Real>(d, tbl, specs, opt.lowPrec));

					//interleave devices so that consecutive engines are on different devices
					for(size_t j = 0; j < opt.perDevice; j++) {
						for(size_t i = 0; i < data.size(); i++) {
							eng.emplace_back(new Engine<Real>(data[i], opt.batch, opt.perDevice - j));
						}
					}
					busy.assign(eng.size(), 0);
					maxB = eng.front()->maxBatch();
					for(const auto& e : eng) maxB = std::min(maxB, e->maxBatch());
				}

				//@brief     : lease an engine (blocks until one is available)
				//@param hint: preferred engine (e.g. thread id) for load balancing
				//@return    : engine lease (returned to pool when destroyed)
				Lease acquire(const size_t hint) {
					std::unique_lock<std::mutex> lock(mut);
					for(;;) {
						for(size_t k = 0; k < eng.size(); k++) {
							const size_t i = (hint + k) % eng.size();
							if(!busy[i]) {
								busy[i] = 1;
								return Lease(this, i);
							}
						}
						cv.wait(lock);
					}
				}

				//@brief : get the largest batch every engine can process
				size_t maxBatch() const {return maxB;}

				//@brief : get the number of engines
				size_t size() const {return eng.size();}

				//@brief : get the number of devices
				size_t devices() const {return nDev;}

				//@brief : is the cross correlation grid computed in single precision
				bool mixedPrecision() const {return eng.front()->mixedPrecision();}

			private:
				void release(const size_t i) {
					{
						std::lock_guard<std::mutex> lock(mut);
						busy[i] = 0;
					}
					cv.notify_one();
				}
		};

		//@brief: where the time of GPU indexing goes, summed over all worker threads (printed after indexing)
		struct StageTimes {
			enum Stage {Read, Spectra, Wait, Correlate, Interp, Refine, Assemble, Count};
			std::atomic<uint64_t> ns[Count];//nanoseconds spent in each stage (summed over threads)
			std::atomic<uint64_t> pats      ;//patterns that went through indexBatch

			static StageTimes& get() {static StageTimes t; return t;}

			//@brief: time a block of code: StageTimes::Lap lap; ... lap(StageTimes::Spectra); ...
			struct Lap {
				std::chrono::steady_clock::time_point t;
				Lap() : t(std::chrono::steady_clock::now()) {}
				void operator()(const Stage s) {
					const std::chrono::steady_clock::time_point n = std::chrono::steady_clock::now();
					get().ns[s] += (uint64_t)std::chrono::duration_cast<std::chrono::nanoseconds>(n - t).count();
					t = n;
				}
			};

			//@brief        : print the breakdown
			//@param os     : stream to print to
			//@param wall   : wall time of indexing in seconds
			//@param threads: CPU worker threads
			//@param engines: GPU engines (work queues) in the pool
			void print(std::ostream& os, const double wall, const size_t threads, const size_t engines) const {
				static const char* names[Count] = {"read patterns", "CPU: process + back project + SHT", "waiting for a free GPU engine", "GPU: cross correlation + peaks", "CPU: peak interpolation", "GPU: refinement", "CPU: assemble results"};
				double tot = 0;
				for(size_t i = 0; i < Count; i++) tot += ns[i] * 1e-9;
				const std::ios::fmtflags f = os.flags();
				os << "Time breakdown (seconds summed over " << threads << " CPU threads; " << pats << " patterns)\n" << std::fixed;
				for(size_t i = 0; i < Count; i++) {
					const double v = ns[i] * 1e-9;
					os << "\t" << std::left << std::setw(36) << names[i] << std::right << std::setw(10) << std::setprecision(1) << v << " s  " << std::setw(5) << std::setprecision(1) << (tot > 0 ? 100 * v / tot : 0) << "%";
					if(pats > 0 && v > 0) os << "  (" << std::setprecision(0) << pats / v << " pat/s per thread)";
					os << "\n";
				}
				const double gpu = (ns[Correlate] + ns[Refine]) * 1e-9;
				const double cpu = (ns[Read] + ns[Spectra]) * 1e-9;
				os << "\tGPU engines busy " << std::setprecision(0) << (wall > 0 && engines > 0 ? 100 * gpu / (wall * engines) : 0) << "% of the time, CPU threads busy preparing patterns " << (wall > 0 ? 100 * cpu / (wall * threads) : 0) << "%\n";
				const double gpuBusy = wall > 0 && engines > 0 ? gpu / (wall * engines) : 0;
				const double cpuBusy = wall > 0 && threads > 0 ? cpu / (wall * threads) : 0;
				if(gpuBusy >= 0.8 || ns[Wait] * 1e-9 > 0.25 * tot) os << "\t=> GPU bound: the GPU is (nearly) always busy, more CPU threads won't help\n";
				else if(cpuBusy >= 0.8 || cpu > 0.6 * tot)         os << "\t=> CPU bound: preparing patterns on the CPU takes most of the time\n";
				else                                                 os << "\t=> neither GPU nor CPU fully busy (small scan, or batches too small)\n";
				os.flags(f);
			}
			private:
				StageTimes() {for(size_t i = 0; i < Count; i++) ns[i] = 0; pats = 0;}
		};

		//@brief: per thread batched indexer (uses a CPU indexer for spectra and a shared GPU engine pool for correlation)
		template <typename Real>
		class BatchIndexer {
			Indexer<Real>&                        idx ;//CPU indexer (owned by this thread)
			EnginePool<Real>&                     pool;//shared engines
			const size_t                          hint;//engine preference
			std::vector< std::complex<Real> >     spec;//spectra of patterns
			std::vector< Real >                   iq  ;//image quality of patterns
			std::vector< Peak<Real> >             pks ;//coarse peaks
			std::vector< Result<Real> >           cor ;//per pattern, per phase correlation results
			std::vector< RefineJob<Real> >        jobs;//refinement jobs

			public:
				//@brief     : construct a batch indexer
				//@param cpu : CPU indexer (used for image processing + SHT)
				//@param pool: engine pool
				//@param hint: engine preference (e.g. thread index)
				BatchIndexer(Indexer<Real>& cpu, EnginePool<Real>& pool, const size_t hint) : idx(cpu), pool(pool), hint(hint) {}

				//@brief       : index a batch of images
				//@param pats  : pointers to images (row major)
				//@param ref   : should each image be refined (newton's method) [same as indexImage]
				//@param res   : location to write results (pats.size() * n), results for image i at res + i * n
				//@param n     : number of results to keep per image
				//@param ok    : location to write success flag for each image (false if an exception was raised processing it)
				//@template Pix: pixel type
				template <typename Pix>
				void indexBatch(const std::vector<Pix*>& pats, const std::vector<char>& ref, Result<Real>* res, const size_t n, std::vector<char>& ok) {
					const size_t cnt = pats.size();
					const size_t bw  = idx.mBw;
					const size_t nPh = idx.xc.size();
					ok.assign(cnt, 0);
					if(0 == cnt) return;

					//compute spectra on the CPU (into a compacted list of successfully processed images)
					StageTimes::Lap lap;
					StageTimes::get().pats += cnt;
					std::vector<size_t> live;
					spec.resize(cnt * bw * bw);
					iq  .resize(cnt);
					for(size_t i = 0; i < cnt; i++) {
						try {
							iq[live.size()] = idx.computeSpectra(pats[i], spec.data() + live.size() * bw * bw);
							live.push_back(i);
						} catch (std::exception&) {
							//leave ok[i] false
						}
					}
					lap(StageTimes::Spectra);
					if(live.empty()) return;

					//correlate on the GPU in sub batches
					typename EnginePool<Real>::Lease eng = pool.acquire(hint);
					lap(StageTimes::Wait);
					const size_t slP = eng->cubeSize();
					const size_t maxB = eng->maxBatch();
					for(size_t b0 = 0; b0 < live.size(); b0 += maxB) {
						const size_t nb = std::min(maxB, live.size() - b0);

						//coarse peaks for every (pattern, phase)
						pks.resize(nb * nPh);
						eng->correlate(spec.data() + b0 * bw * bw, nb, pks.data());
						lap(StageTimes::Correlate);

						//sub pixel interpolation (cheap, on the CPU)
						cor.resize(nb * nPh);
						jobs.clear();
						for(size_t b = 0; b < nb; b++) {
							for(size_t p = 0; p < nPh; p++) {
								Result<Real>& r = cor[b * nPh + p];
								r.corr  = interpPeak(pks[b * nPh + p], slP, r.qu);
								r.qu[3] = 0;
								r.phase = (int)p;
								r.iq    = iq[b0 + b];
								if(ref[live[b0 + b]]) jobs.push_back(makeJob(b, p, r.qu));
							}
						}

						lap(StageTimes::Interp);

						//newton's method refinement of peaks
						if(!jobs.empty()) {
							eng->refine(jobs.data(), jobs.size());
							for(const RefineJob<Real>& j : jobs) {
								Result<Real>& r = cor[j.pattern * nPh + j.phase];
								r.corr = j.corr;
								std::copy(j.eu, j.eu + 3, r.qu);
							}
						}

						//pseudo symmetric variants are always refined
						jobs.clear();
						for(size_t b = 0; b < nb; b++) {
							for(size_t p = 0; p < nPh; p++) {
								for(const xtal::Quat<Real>& q : idx.pSym[p]) {
									Real eu[3];
									Indexer<Real>::pseudoSymEuler(cor[b * nPh + p].qu, q, eu);
									jobs.push_back(makeJob(b, p, eu));
								}
							}
						}
						if(!jobs.empty()) eng->refine(jobs.data(), jobs.size());
						lap(StageTimes::Refine);

						//assemble results in the same order as Indexer::indexImage
						size_t iJob = 0;
						for(size_t b = 0; b < nb; b++) {
							const size_t i = live[b0 + b];
							Result<Real>* const pRes = res + i * n;
							Indexer<Real>::clearResults(pRes, n);
							for(size_t p = 0; p < nPh; p++) {
								Indexer<Real>::insertResult(pRes, n, cor[b * nPh + p]);
								for(size_t k = 0; k < idx.pSym[p].size(); k++) {
									const RefineJob<Real>& j = jobs[iJob++];
									Result<Real> r;
									r.corr  = j.corr;
									r.iq    = iq[b0 + b];
									r.phase = (int)p;
									std::copy(j.eu, j.eu + 3, r.qu);
									r.qu[3] = 0;
									Indexer<Real>::insertResult(pRes, n, r);
								}
							}
							idx.finalizeResults(pRes, n);
							ok[i] = 1;
						}
						lap(StageTimes::Assemble);
					}
				}

			private:
				static RefineJob<Real> makeJob(const size_t b, const size_t p, Real const * eu) {
					RefineJob<Real> j;
					j.pattern = (uint32_t)b;
					j.phase   = (uint32_t)p;
					std::copy(eu, eu + 3, j.eu);
					j.corr    = 0;
					return j;
				}
		};

		//@brief    : parse a comma separated list of device ordinals ("all" or "" for all devices)
		//@param str: string to parse
		//@return   : device list
		inline std::vector<int> parseDevices(const std::string& str) {
			std::vector<int> devs;
			if(str.empty() || "all" == str) return devs;
			size_t pos = 0;
			while(pos <= str.size()) {
				const size_t next = str.find(',', pos);
				const std::string tok = str.substr(pos, next == std::string::npos ? std::string::npos : next - pos);
				if(!tok.empty()) {
					size_t used = 0;
					const int v = std::stoi(tok, &used);
					if(used != tok.size() || v < 0) throw std::runtime_error("invalid GPU device list `" + str + "'");
					devs.push_back(v);
				}
				if(next == std::string::npos) break;
				pos = next + 1;
			}
			return devs;
		}

	}//gpu

}//emsphinx

#endif//_EMSPHINX_GPU_INDEXER_H_
