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

//Simulate an EDAX style EBSD scan (.up1 patterns + .ang ground truth + namelist) from an SHT master pattern.
//Used for regression testing IndexEBSD (CPU vs GPU, old vs new builds, and against the known orientations).
//
//usage: MakeTestScan master.sht outdir [width=24] [height=16] [noise=0.05] [seed=1] [patW=96] [patH=72] [conj=0]
//  writes outdir/scan.up1, outdir/truth.ang and outdir/scan.nml (indexes with scandims = truth.ang)
//  orientations are random, but grouped into grains so neighbouring points share orientations

#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "idx/master.hpp"
#include "modality/ebsd/detector.hpp"
#include "sht/square_sht.hpp"
#include "xtal/orientation_map.hpp"
#include "xtal/rotations.hpp"
#include "xtal/quaternion.hpp"

typedef double Real;
using namespace emsphinx;

//@brief: bilinear lookup in a square lambert hemisphere grid (grid points at i / (dim-1))
Real lookup(std::vector<Real> const& g, const size_t dim, Real X, Real Y) {
	X *= (dim - 1); Y *= (dim - 1);
	const size_t x0 = std::min<size_t>((size_t)X, dim - 2), y0 = std::min<size_t>((size_t)Y, dim - 2);
	const Real fx = X - x0, fy = Y - y0;
	return (g[ y0      * dim + x0] * (1 - fx) + g[ y0      * dim + x0 + 1] * fx) * (1 - fy)
	     + (g[(y0 + 1) * dim + x0] * (1 - fx) + g[(y0 + 1) * dim + x0 + 1] * fx) *      fy ;
}

//master pattern on the sphere evaluated by interpolation from a fine square lambert grid
struct Sphere {
	size_t dim;
	std::vector<Real> nh, sh;
	Sphere(std::complex<Real> const * alm, const size_t bw, const size_t d) : dim(d), nh(d * d), sh(d * d) {
		square::DiscreteSHT<Real> sht(dim, bw, square::Layout::Lambert);
		sht.synthesize(alm, nh.data(), sh.data());
	}
	Real operator()(Real const * n) const {
		Real X, Y;
		square::lambert::sphereToSquare(n[0], n[1], n[2], X, Y);
		return lookup(std::signbit(n[2]) ? sh : nh, dim, X, Y);
	}
};

int main(int argc, char* argv[]) {
	if(argc < 3) {
		std::cout << "usage: " << argv[0] << " master.sht outdir [width=24] [height=16] [noise=0.05] [seed=1] [patW=96] [patH=72] [conj=0]\n";
		return EXIT_FAILURE;
	}
	try {
		const std::string mpFile = argv[1];
		const std::string outDir = std::string(argv[2]) + "/";
		const uint32_t    scnW   = argc > 3 ? std::stoul(argv[3]) : 24;
		const uint32_t    scnH   = argc > 4 ? std::stoul(argv[4]) : 16;
		const Real        noise  = argc > 5 ? std::stod (argv[5]) : 0.05;
		const uint64_t    seed   = argc > 6 ? std::stoull(argv[6]) : 1;
		const size_t      patW   = argc > 7 ? std::stoul(argv[7]) : 96;
		const size_t      patH   = argc > 8 ? std::stoul(argv[8]) : 72;
		const bool        conj   = argc > 9 ? 0 != std::stoi(argv[9]) : false;

		//detector (EDAX conventions, binned camera)
		const Real xStar = 0.502, yStar = 0.695, zStar = 0.640;//tsl pattern center
		const Real delta = 59.2 * 640 / patW;//pixel size in microns (constant physical detector width)
		const Real thetac = 10;//camera tilt

		//master pattern
		MasterSpectra<Real> mp(mpFile);
		const size_t bw = std::min<size_t>(mp.getBw(), 128);//well above the indexing bandwidth, keeps the synthesis fast
		mp.resize((uint16_t)bw);
		Sphere sph(mp.data(), bw, 2 * bw + 1);
		emsphinx::ebsd::Geometry<Real> geom;
		geom.sampleTilt(mp.getSig());
		geom.cameraTilt(thetac);
		geom.cameraSize(patW, patH, delta);
		geom.patternCenterTSL(xStar, yStar, zStar);
		const bool flip = true;//EDAX up1 images are stored top row first

		//detector directions for each pixel (file order), checked against the forward projection the indexer uses
		std::vector<Real> dirs(patW * patH * 3);
		Real worst = 0;
		for(size_t r = 0; r < patH; r++) {
			for(size_t c = 0; c < patW; c++) {
				Real X = (Real(c) + Real(0.5)) / patW;
				Real Y = (Real(r) + Real(0.5)) / patH;
				if(flip) Y = Real(1) - Y;
				Real* n = dirs.data() + (r * patW + c) * 3;
				geom.sampleDir(X - Real(0.5), Y - Real(0.5), n);
				image::BiPix<Real> pix;
				if(!geom.interpolatePixel(n, &pix, flip)) throw std::runtime_error("detector pixel does not project back onto the detector");
				//the dominant interpolation weight must be on this pixel
				Real best = -1; size_t bi = 0;
				for(size_t k = 0; k < 4; k++) if(pix.wgts[k] > best) {best = pix.wgts[k]; bi = pix.inds[k];}
				if(bi != r * patW + c) worst = std::max<Real>(worst, 1);
			}
		}
		if(worst > 0) std::cout << "warning: detector round trip is not pixel exact\n";

		//grains: random orientations on a coarse grid, each scan point takes the nearest grain
		std::mt19937_64 gen(seed);
		std::normal_distribution<Real> nDist(0, 1);
		std::uniform_real_distribution<Real> uDist(0, 1);
		const size_t nGrn = std::max<size_t>(4, (scnW * scnH) / 24);
		std::vector<Real> gx(nGrn), gy(nGrn);
		std::vector< xtal::Quat<Real> > gq(nGrn);
		for(size_t i = 0; i < nGrn; i++) {
			gx[i] = uDist(gen) * scnW;
			gy[i] = uDist(gen) * scnH;
			Real q[4] = {nDist(gen), nDist(gen), nDist(gen), nDist(gen)};
			const Real m = std::sqrt(q[0]*q[0] + q[1]*q[1] + q[2]*q[2] + q[3]*q[3]);
			const Real s = q[0] < 0 ? -1 : 1;
			gq[i] = xtal::Quat<Real>(s * q[0] / m, s * q[1] / m, s * q[2] / m, s * q[3] / m);
		}

		//output map with ground truth
		xtal::OrientationMap<Real> om(scnW, scnH, Real(0.5), Real(0.5));
		om.phsList.push_back(mp.phase());
		om.calib.sTlt  = mp.getSig();
		om.calib.cTlt  = thetac;
		om.calib.ven   = ::ebsd::Calibration<Real>::Vendor::EDAX;
		om.calib.ratio = Real(patW) / patH;
		om.calib.xStar = xStar;
		om.calib.yStar = yStar;
		om.calib.zStar = zStar;

		//up1 file (version 1 header: version, width, height, data offset)
		std::ofstream up(outDir + "scan.up1", std::ios::binary);
		if(!up) throw std::runtime_error("couldn't create " + outDir + "scan.up1");
		const int32_t hdr[4] = {1, (int32_t)patW, (int32_t)patH, 16};
		up.write((char const*)hdr, sizeof(hdr));

		std::vector<Real> pat(patW * patH);
		std::vector<uint8_t> pix(patW * patH);
		for(uint32_t j = 0; j < scnH; j++) {
			for(uint32_t i = 0; i < scnW; i++) {
				size_t g = 0;
				Real bd = INFINITY;
				for(size_t k = 0; k < nGrn; k++) {
					const Real d = (gx[k] - i) * (gx[k] - i) + (gy[k] - j) * (gy[k] - j);
					if(d < bd) {bd = d; g = k;}
				}
				const xtal::Quat<Real>& q = gq[g];
				const xtal::Quat<Real>  r = conj ? q.conj() : q;

				//simulate: rotate each detector direction into the crystal frame and look up the master pattern
				Real vMin = INFINITY, vMax = -INFINITY;
				for(size_t p = 0; p < patW * patH; p++) {
					Real v[3];
					r.rotateVector(dirs.data() + p * 3, v);
					pat[p] = sph(v);
					vMin = std::min(vMin, pat[p]);
					vMax = std::max(vMax, pat[p]);
				}

				//smooth background + noise, quantize to 8 bit
				for(size_t p = 0; p < patW * patH; p++) {
					const size_t r0 = p / patW, c0 = p % patW;
					const Real dx = (Real(c0) / patW - Real(0.5)), dy = (Real(r0) / patH - Real(0.3));
					const Real bg = std::exp(-(dx * dx + dy * dy) * 3);
					Real v = (pat[p] - vMin) / (vMax - vMin);
					v = Real(0.15) + Real(0.35) * v + Real(0.45) * bg + noise * nDist(gen);
					pix[p] = (uint8_t)std::max<Real>(0, std::min<Real>(255, std::round(v * 255)));
				}
				up.write((char const*)pix.data(), pix.size());

				const size_t idx = j * scnW + i;
				om.qu    [idx] = q;
				om.phase [idx] = 0;
				om.metric[idx] = 1;
				om.imQual[idx] = 1;
			}
		}
		up.close();
		om.write(outDir + "truth.ang");

		//copy of the master pattern next to the scan (namelist paths are relative to ipath)
		{
			std::ifstream src(mpFile, std::ios::binary);
			std::ofstream dst(outDir + "master.sht", std::ios::binary);
			dst << src.rdbuf();
			if(!dst) throw std::runtime_error("couldn't copy master pattern");
		}

		//namelist
		std::ofstream nml(outDir + "scan.nml");
		nml << " &EMSphInx\n";
		nml << " ipath      = '" << outDir << "',\n";
		nml << " patfile    = 'scan.up1',\n";
		nml << " masterfile = 'master.sht',\n";
		nml << " patdims    = " << patW << ", " << patH << ",\n";
		nml << " circmask   = -1,\n";
		nml << " gausbckg   = .FALSE.,\n";
		nml << " nregions   = 4,\n";
		nml << " delta      = " << delta << ",\n";
		nml << " pctr       = " << xStar << ", " << yStar << ", " << zStar << ",\n";
		nml << " vendor     = 'EDAX',\n";
		nml << " thetac     = " << thetac << ",\n";
		nml << " scandims   = 'truth.ang',\n";
		nml << " roimask    = '',\n";
		nml << " bw         = 53,\n";
		nml << " normed     = .TRUE.,\n";
		nml << " refine     = .TRUE.,\n";
		nml << " nthread    = 0,\n";
		nml << " batchsize  = 0,\n";
		nml << " opath      = '" << outDir << "',\n";
		nml << " datafile   = 'out.h5',\n";
		nml << " vendorfile = 'out.ang',\n";
		nml << " ipfmap     = 'ipf.png',\n";
		nml << " qualmap    = 'qual.png'\n";
		nml << " /\n";
		std::cout << "wrote " << scnW << "x" << scnH << " scan of " << patW << "x" << patH << " patterns (" << nGrn << " grains) to " << outDir << '\n';
	} catch (std::exception& e) {
		std::cout << e.what() << '\n';
		return EXIT_FAILURE;
	}
	return EXIT_SUCCESS;
}
