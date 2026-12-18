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

//Compare two orientation maps point by point (crystal symmetry aware).
//usage: CompareMaps a.ang b.ang [tolDeg=0.1] [maxFrac=0] [--no-metric] [--metric-tol=X]
//  a / b         : .ang, .ctf or EMSphInx .h5 maps of the same scan
//  tolDeg        : points whose disorientation exceeds this count as mismatches
//  maxFrac       : fail (exit 1) if more than this fraction of points mismatch
//  --no-metric   : don't compare the quality metric (e.g. when b is a ground truth map)
//  --metric-tol=X: also fail if the quality metric (e.g. CI / cross correlation) differs by more than X anywhere
//exit code: 0 pass, 1 regression, 2 error

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "xtal/orientation_map.hpp"

typedef double Real;

int main(int argc, char* argv[]) {
	std::vector<std::string> pos;
	bool metric = true;
	double metricTol = -1;
	for(int i = 1; i < argc; i++) {
		const std::string a(argv[i]);
		if("--no-metric" == a) metric = false;
		else if(0 == a.find("--metric-tol=")) metricTol = std::stod(a.substr(13));
		else pos.push_back(a);
	}
	if(pos.size() < 2) {
		std::cout << "usage: " << argv[0] << " a.ang b.ang [tolDeg=0.1] [maxFrac=0] [--no-metric] [--metric-tol=X]\n";
		return 2;
	}
	try {
		const Real tol     = pos.size() > 2 ? std::stod(pos[2]) : 0.1;
		const Real maxFrac = pos.size() > 3 ? std::stod(pos[3]) : 0;
		for(int k = 0; k < 2; k++) if(!std::ifstream(pos[k])) throw std::runtime_error("couldn't open " + pos[k]);
		H5::Exception::dontPrint();
		xtal::OrientationMap<Real> a(pos[0]), b(pos[1]);
		if(a.width != b.width || a.height != b.height) throw std::runtime_error("maps have different dimensions");
		if(a.phsList.empty() || b.phsList.empty()) throw std::runtime_error("maps have no phases");

		const size_t num = a.qu.size();
		std::vector<Real> ang(num);
		size_t phsMis = 0, bad = 0;
		Real worstMetric = 0;
		for(size_t i = 0; i < num; i++) {
			const size_t pa = a.phase[i], pb = b.phase[i];
			if(pa >= a.phsList.size() || pb >= b.phsList.size()) throw std::runtime_error("phase index out of range");
			if(a.phsList[pa].pg.number() != b.phsList[pb].pg.number()) {
				++phsMis;
				ang[i] = 180;
			} else {
				Real dis[4];
				a.phsList[pa].pg.disoQu(a.qu[i].data(), b.qu[i].data(), dis);
				ang[i] = std::acos(std::min<Real>(1, std::fabs(dis[0]))) * 2 * 180 / M_PI;
			}
			if(ang[i] > tol) ++bad;
			if(metric) worstMetric = std::max<Real>(worstMetric, std::fabs(a.metric[i] - b.metric[i]));
		}

		std::vector<Real> srt(ang);
		std::sort(srt.begin(), srt.end());
		Real mean = 0;
		for(const Real& v : ang) mean += v;
		mean /= num;
		const Real frac = Real(bad) / num;

		std::cout << std::setprecision(4);
		std::cout << "points          : " << num << " (" << a.width << " x " << a.height << ")\n";
		std::cout << "disorientation  : mean " << mean << " deg, median " << srt[num / 2] << " deg, 99% " << srt[std::min(num - 1, num * 99 / 100)] << " deg, max " << srt.back() << " deg\n";
		std::cout << "phase mismatches: " << phsMis << '\n';
		std::cout << "above " << tol << " deg   : " << bad << " (" << 100 * frac << "%, allowed " << 100 * maxFrac << "%)\n";
		if(metric) std::cout << "max metric diff : " << worstMetric << '\n';
		const bool pass = frac <= maxFrac && (!metric || metricTol < 0 || worstMetric <= metricTol);
		std::cout << (pass ? "PASS\n" : "FAIL\n");
		return pass ? 0 : 1;
	} catch (std::exception& e) {
		std::cout << "error: " << e.what() << '\n';
		return 2;
	} catch (...) {
		std::cout << "error: couldn't read " << pos[0] << " / " << pos[1] << '\n';
		return 2;
	}
}
