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
 *                                                                     *
 * Interested in a commercial license? Contact:                        *
 *                                                                     *
 * Center for Technology Transfer and Enterprise Creation              *
 * 4615 Forbes Avenue, Suite 302                                       *
 * Pittsburgh, PA 15213                                                *
 *                                                                     *
 * phone. : 412.268.7393                                               *
 * email  : innovation@cmu.edu                                         *
 * website: https://www.cmu.edu/cttec/                                 *
 *                                                                     *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include <iomanip>
#include <atomic>

#include "util/threadpool.hpp"
#include "util/timer.hpp"
#include "util/nml.hpp"
#include "util/sysnames.hpp"
#include "modality/ebsd/pattern.hpp"

#include "modality/ebsd/nml.hpp"

#include "modality/ebsd/idx.hpp"
#include "modality/ebsd/nlpar.hpp"
#include "modality/ebsd/hexgrid.hpp"

#ifdef __linux__
	#include <sched.h>
#endif

//@brief : get the number of CPUs this process may run on (respects batch scheduler / cgroup affinity masks)
//@return: number of usable CPUs
size_t usableCpus() {
#ifdef __linux__
	cpu_set_t set;
	CPU_ZERO(&set);
	if(0 == sched_getaffinity(0, sizeof(set), &set)) {
		const int n = CPU_COUNT(&set);
		if(n > 0) return (size_t)n;
	}
#endif
	return ThreadPool::Concurrency();
}

int main(int argc, char *argv[]) {

try {

	typedef double Real;//should we use float, double, or long double for calculations?

	////////////////////////////////////////////////////////////////////////
	//                          Parse Arguments                           //
	////////////////////////////////////////////////////////////////////////

	//parse optional arguments
	bool useGpu = emsphinx::gpu::available();//default to the GPU when it was compiled in (and a device is present)
	bool gpuRequested = false;//did the user explicitly ask for the GPU
	emsphinx::gpu::Options gpuOpt;
	int threads = -1;//thread count override (-1 to use namelist value)
	int nparCli = -1, nlparCli = -1;//pattern averaging overrides (-1 to use namelist values)
	double lamCli = -1;
	std::vector<std::string> pos;
	for(int i = 1; i < argc; i++) {
		const std::string arg(argv[i]);
		auto value = [&](const std::string& key)->std::string {//get value of --key=value or --key value
			if(arg.size() > key.size() && '=' == arg[key.size()]) return arg.substr(key.size() + 1);
			if(i + 1 >= argc) throw std::runtime_error("missing value for " + key);
			return std::string(argv[++i]);
		};
		auto is = [&](const std::string& key)->bool {return arg == key || 0 == arg.compare(0, key.size() + 1, key + "=");};
		if     (arg == "--cpu"         ) {useGpu = false;}
		else if(is("--threads"        )) {threads = std::stoi(value("--threads")); if(threads < 0) throw std::runtime_error("negative thread count");}
		else if(arg == "--gpu"         ) {useGpu = gpuRequested = true;}
		else if(is("--gpus"           )) {useGpu = gpuRequested = true; gpuOpt.devices   = emsphinx::gpu::parseDevices(value("--gpus"));}
		else if(is("--gpu-batch"      )) {useGpu = gpuRequested = true; gpuOpt.batch     = (size_t)std::stoul(value("--gpu-batch"  ));}
		else if(is("--gpu-streams"    )) {useGpu = gpuRequested = true; gpuOpt.perDevice = (size_t)std::stoul(value("--gpu-streams"));}
		else if(arg == "--gpu-float"   ) {useGpu = gpuRequested = true; gpuOpt.lowPrec   = true;}
		else if(arg == "--npar"        ) {nparCli  = 1;}
		else if(is("--npar"           )) {nparCli  = std::stoi(value("--npar" ));}
		else if(arg == "--nlpar"       ) {nlparCli = 3;}
		else if(is("--nlpar-lambda"   )) {lamCli   = std::stod(value("--nlpar-lambda"));}
		else if(is("--nlpar"          )) {nlparCli = std::stoi(value("--nlpar"));}
		else if(arg == "--no-average"  ) {nparCli = nlparCli = 0;}
		else if(arg.size() > 2 && 0 == arg.compare(0, 2, "--")) throw std::runtime_error("unknown option " + arg);
		else pos.push_back(arg);
	}

	//check argument count
	if(1 != pos.size()) {
		std::cout << "useage: ";
		std::cout << "\tindex using a nml file : " << argv[0] << " [options] input.nml\n";
		std::cout << "\tgenerate a template nml: " << argv[0] << " -t\n";
		std::cout << "options:\n";
		std::cout << "\t--cpu              : index on the CPU only (default when no GPU is available)\n";
		std::cout << "\t--gpu              : index on all visible GPUs (default when compiled with CUDA and a GPU is present)\n";
		std::cout << "\t--gpus=0,1,...     : index on the listed GPUs (ordinals are relative to CUDA_VISIBLE_DEVICES)\n";
		std::cout << "\t--gpu-batch=N      : maximum number of patterns per GPU batch (default: chosen from free GPU memory)\n";
		std::cout << "\t--gpu-streams=N    : concurrent work queues per GPU (default: 2)\n";
		std::cout << "\t--gpu-float        : faster GPU indexing: the cross correlation grid (GEMMs, FFTs, peak search) in single precision,\n";
		std::cout << "\t                     tables, pattern spectra and refinement stay in double precision\n";
		std::cout << "\t--threads=N        : number of CPU worker threads, overrides the namelist 'nthread' value (0 for all usable CPUs)\n";
		std::cout << "\t--npar[=N]         : average each pattern with its neighbors before indexing ((2N+1)x(2N+1) window, default N=1)\n";
		std::cout << "\t--nlpar[=N]        : non-local (similarity weighted) pattern averaging, search window (2N+1)x(2N+1), default N=3\n";
		std::cout << "\t--nlpar-lambda=X   : NLPAR smoothing strength (default 0.7, larger averages more)\n";
		std::cout << "\t--no-average       : ignore npar / nlpar settings in the namelist\n";
		std::cout << "\t                     (these override the namelist 'npar', 'nlpar' and 'nlparlambda' values)\n";
		std::cout << "\tCPU worker threads do image processing + spherical harmonic transforms in both modes,\n";
		std::cout << "\t'nthread = 0' uses every CPU in this process' affinity mask (e.g. the CPUs allocated by Slurm)\n";
		std::cout << "\tGPU support compiled: " << (emsphinx::gpu::available() ? "yes" : "no") << "\n";
		return EXIT_FAILURE;
	}

	//check for template request
	const std::string nmlName(pos[0]);
	if(0 == nmlName.compare("-t")) {
		std::ofstream os(std::string("IndexEBSD") + ".nml");//create programname.nml (in the future argv[0] could be used with std::filesystem to remove full path)
		emsphinx::ebsd::Namelist nml;
		nml.defaults();
		os << nml.to_string();
		return EXIT_SUCCESS;
	}

	//read nml and parse
	emsphinx::ebsd::Namelist nml;
	{
		std::ifstream is(nmlName);
		std::string str((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
		std::string warning = nml.from_string(str);
		if(!warning.empty()) {
			std::cout << "\n * * * * * * warning: some namelist parameters weren't used: " << warning << " * * * * * * \n" << std::endl;
		}
	}

	//apply thread count override and respect the affinity mask when using all CPUs
	if(threads >= 0) nml.nThread = threads;
	if(0 == nml.nThread) nml.nThread = (int32_t)usableCpus();

	//a scan stopped early has fewer patterns than its header promises: index the complete rows
	{
		std::shared_ptr<emsphinx::ebsd::PatternFile> pat = emsphinx::ebsd::PatternFile::Read(nml.patFile, nml.patName, nml.patDims[0], nml.patDims[1]);
		//EDAX stores a hex grid scan as a uniform raster of the shorter row length: that is already the square grid
		if(nml.hexGrid[0] > 0 && emsphinx::ebsd::HexLayout::Uniform == emsphinx::ebsd::HexFileLayout(pat->numPat(), nml.hexGrid[0], nml.hexGrid[1], nml.hexGrid[2])) {
			std::cout << "hex grid scan: the pattern file holds " << nml.scanDims[0] << " patterns per row, read as a " << nml.scanDims[0] << " x " << nml.scanDims[1] << " square grid\n";
			nml.hexGrid[0] = nml.hexGrid[1] = nml.hexGrid[2] = 0;
		}
		const size_t rows = emsphinx::ebsd::CompleteScanRows(pat->numPat(), nml.scanDims[0], nml.scanDims[1], nml.hexGrid);
		if(rows < (size_t)nml.scanDims[1]) {
			const size_t need = (size_t)nml.scanDims[0] * nml.scanDims[1];//hex scans: EDAX stores min(NCOLS_ODD, NCOLS_EVEN) patterns per row
			if(0 == rows) throw std::runtime_error("the pattern file has " + std::to_string(pat->numPat()) + " patterns: not even one complete scan row");
			std::cout << "\n * * * * * * warning: the pattern file has " << pat->numPat() << " patterns but the scan has " << need << " points (" << need - pat->numPat()
			          << " missing, the scan was probably stopped early): indexing the first " << rows << " of " << nml.scanDims[1] << " rows * * * * * * \n" << std::endl;
			nml.scanDims[1] = (int32_t)rows;
			if(nml.hexGrid[0] > 0) nml.hexGrid[2] = (int)rows;
		}
	}

	//neighbor pattern averaging (NPAR / NLPAR): write an averaged pattern file and index that instead
	if(nparCli  >= 0) {nml.nparRad  = nparCli ; if(nparCli  > 0) nml.nlparRad = 0;}
	if(nlparCli >= 0) {nml.nlparRad = nlparCli; if(nlparCli > 0) nml.nparRad  = 0;}
	if(lamCli    > 0) nml.nlparLam = lamCli;
	//the averaged patterns are kept in memory unless parfile asks for a file (that file is twice the size
	//of 8 bit input, which can fill a home directory quota)
	std::shared_ptr<emsphinx::ebsd::PatternFile> averaged;
	if(nml.nparRad > 0 || nml.nlparRad > 0) {
		emsphinx::ebsd::PatternAverage avg;
		avg.mode   = nml.nlparRad > 0 ? emsphinx::ebsd::PatternAverage::Mode::NLPAR : emsphinx::ebsd::PatternAverage::Mode::NPAR;
		avg.radius = nml.nlparRad > 0 ? nml.nlparRad : nml.nparRad;
		avg.lambda = nml.nlparLam;
		const bool toFile = !nml.parFile.empty();
		const std::string out = nml.opath + nml.parFile;
		if(toFile && out == nml.patFile) throw std::runtime_error("averaged pattern file would overwrite the input patterns");
		std::shared_ptr<emsphinx::ebsd::PatternFile> pat = emsphinx::ebsd::OpenScanPatterns(nml.patFile, nml.patName, nml.patDims[0], nml.patDims[1], nml.hexGrid, (size_t)nml.scanDims[0] * nml.scanDims[1]);
		std::vector<char> mask = nml.roi.buildMask(nml.scanDims[0], nml.scanDims[1]);
		if(std::none_of(mask.begin(), mask.end(), [](char c){return c != 0;})) mask.clear();//no roi -> everything
		Timer t;
		auto log = [](const std::string& msg){std::cout << msg << std::endl;};
		if(toFile) {
			avg.run(*pat, nml.scanDims[0], nml.scanDims[1], mask, out, nml.nThread, log);
			nml.patFile = out;
			nml.patName.clear();
		} else {
			averaged = avg.runInMemory(*pat, nml.scanDims[0], nml.scanDims[1], mask, nml.nThread, log);
		}
		std::cout << "pattern averaging took " << t.poll() << " s\n";
		nml.hexGrid[0] = nml.hexGrid[1] = nml.hexGrid[2] = 0;//the averaged patterns are already on the square grid
	}

	////////////////////////////////////////////////////////////////////////
	//                    Read Inputs / Build Indexers                    //
	////////////////////////////////////////////////////////////////////////

	emsphinx::ebsd::IndexingData<Real> idxData(nml, averaged);//averaged: patterns averaged in memory (null: read nml.patFile)

	//switch to the GPU backend if requested / available
	if(useGpu) {
		const int nDev = emsphinx::gpu::deviceCount();
		if(nDev < 1) {
			if(gpuRequested) throw std::runtime_error(emsphinx::gpu::available() ? "GPU indexing requested but no CUDA devices are visible" : "GPU indexing requested but EMSphInx was built without CUDA (-DEMSPHINX_BUILD_CUDA=ON)");
			useGpu = false;
		} else {
			idxData.enableGpu(gpuOpt);
		}
	}

	////////////////////////////////////////////////////////////////////////
	//                             Print Info                             //
	////////////////////////////////////////////////////////////////////////

	//lets print some information before indexing gets started
	std::cout << '\n' << std::boolalpha;
	std::cout << "Running program \"" << argv[0] << "\"\n";
	std::cout << "\tCompiled From        : " << __FILE__ << '\n';
	std::cout << "\tGit Branch           : " << emsphinx::GitBranch << '\n';
	std::cout << "\tCommit Hash          : " << emsphinx::GitHash << '\n';
	std::cout << "\tVersion String       : " << emsphinx::Version << '\n';
	std::cout << '\n';
	std::cout << "Geometry\n";
	std::cout << "\tSample Tilt          : " << idxData.phases.front().getSig() << " degrees\n";
	std::cout << "\tScintillator Distance: " << idxData.geom.sDst << " microns\n";
	std::cout << "\tCamera Tilt          : " << idxData.geom.dTlt << " degrees\n";
	std::cout << "\tCamera               : " << nml.patDims[0] << " x " << nml.patDims[1] << " with " << idxData.geom.pX << " micron pixels\n";
	std::cout << "\tPattern Center       : " << idxData.geom.cX << ", " << idxData.geom.cY << " fractional pixels\n";
	std::cout << "\tCircular Mask        : " << idxData.geom.circ << "\n";
	std::cout << "\tVertical Flip        : " << idxData.geom.flip << "\n";
	std::cout << "\n";
	std::cout << "Indexing patterns from \"" << nml.patFile;
	if(!nml.patName.empty()) std::cout << ":/" << nml.patName;
	std::cout << "\"\n";
	std::cout << "\tScan Dimensions      : " << nml.scanDims[0] << " x " << nml.scanDims[1] << " pixels\n";
	std::cout << "\tScan Resolution      : " << nml.scanSteps[0] << " x " << nml.scanSteps[1]  << " microns\n";
	std::cout << "\tPattern bitdepth     : " << idxData.pat->pixBytes() * 8 << '\n';
	std::cout << "\tTotal Patterns       : " << idxData.pat->numPat() << '\n';
	std::cout << "\tAHE grid points      : " << nml.nRegions << '\n';
	std::cout << "\n";
	std::cout << "Against master pattern" << (idxData.phases.size() > 1 ? "s" : "") << ":\n";
	for(size_t i = 0; i < nml.masterFiles.size(); i++) {
		std::cout << "\tFile Name            : " << nml.masterFiles[i] << '\n';
		std::cout << "\tPoint Group          : " << idxData.phases[i].pointGroup().name() << '\n';
		std::cout << "\tZ Rotational Symmetry: " << (int)idxData.phases[i].pointGroup().zRot() << '\n';
		std::cout << "\tEquatorial Mirror    : " << (idxData.phases[i].pointGroup().zMirror() ? "yes" : "no") << '\n';
	}
	std::cout << "\n";
	std::cout << "Indexing with\n";
	std::cout << "\tBandwidth            : " << nml.bw << '\n';
	std::cout << "\tSide Length          : " << fft::fastSize(uint32_t(2 * nml.bw - 1)) << '\n';
	std::cout << "\tROI Mask             : " << ( !nml.roi.hasShape() ? "entire scan" : nml.roi.to_string() )<< '\n';
	std::cout << "\tThread Count         : " << idxData.threadCount << '\n';
	std::cout << "\tBatch Size           : " << idxData.batchSize << '\n';
	std::cout << "\tBackend              : " << (idxData.usingGpu() ? "GPU (CUDA)" : "CPU") << '\n';
	if(idxData.usingGpu()) {
		const std::vector<int> devs = gpuOpt.devices.empty() ? [](){std::vector<int> v; for(int i = 0; i < emsphinx::gpu::deviceCount(); i++) v.push_back(i); return v;}() : gpuOpt.devices;
		for(const int d : devs) std::cout << "\tGPU " << d << "                : " << emsphinx::gpu::deviceDescription(d) << '\n';
		std::cout << "\tGPU Engines          : " << idxData.gpuPool->size() << " (" << idxData.gpuPool->size() / std::max<size_t>(1, idxData.gpuPool->devices()) << " per device)\n";
		std::cout << "\tGPU Batch Size       : " << idxData.gpuPool->maxBatch() << '\n';
		std::cout << "\tGPU Precision        : " << (idxData.gpuPool->mixedPrecision() ? "mixed (single precision cross correlation, double precision refinement)" : "double") << '\n';
	}
	std::cout.flush();

	// const std::pair<size_t, size_t> scaleSize = idxData.indexers.front()->rescaledSize();
	// std::cout << "\tPatterns Resized To  : " << scaleSize.first << 'x' << scaleSize.second << '\n';
	std::cout << std::endl;

	////////////////////////////////////////////////////////////////////////
	//                            Do Indexing                             //
	////////////////////////////////////////////////////////////////////////

	//build thread pool and get start time
	ThreadPool pool(idxData.threadCount);//pool
	time_t tmStart = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());

	//queue parallel indexing
	Timer t;
	size_t batches = idxData.pat->numPat() / idxData.batchSize;//how many batches are needed
	if(batches * idxData.batchSize < idxData.pat->numPat()) ++batches;//extra batch for leftovers
	for(size_t i = 0; i < batches; i++) {//loop over batches
		pool.schedule(std::bind(idxData.workItem, std::placeholders::_1));//queue indexing
	}

	//wait for indexing to complete
	const std::chrono::milliseconds uptFreq(1000);//milliseconds between updates
	while(!pool.waitAll(uptFreq)) {
		//get the time elapsed since we started (without resetting the reference point)
		const double elapsed = t.poll(false);
		const double percent = double(idxData.idxCtr) / idxData.numIdx;
		const double rate = elapsed / percent;//estimate seconds per %
		const double remaining = rate * (1.0 - percent);//estimate seconds left

		//print update
		std::cout << '\r';
		Timer::PrintSeconds(elapsed  , std::cout);
		std::cout << " elapsed, " << std::fixed << std::setprecision(1) << percent * 100          << "% complete, ";
		Timer::PrintSeconds(remaining, std::cout);
		std::cout << " remaining   ";
		std::cout.flush();
	}

	const double total = t.poll();
	time_t tmEnd = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
	std::cout << '\n' << total << "s to index (" << double(idxData.numIdx) / total << " pat/s)\n";
	if(idxData.usingGpu()) emsphinx::gpu::StageTimes::get().print(std::cout, total, idxData.threadCount, idxData.gpuPool->size());

	////////////////////////////////////////////////////////////////////////
	//                            Save Outputs                            //
	////////////////////////////////////////////////////////////////////////

	idxData.save(tmStart, tmEnd, total);

	//done
	return 0;

} catch (std::exception& e) {
	std::cout << e.what() << '\n';
	return EXIT_FAILURE;
}

}
