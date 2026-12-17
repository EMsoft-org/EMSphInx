/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                     *
 * Copyright (c) 2019, De Graef Group, Carnegie Mellon University      *
 * All rights reserved.                                                *
 *                                                                     *
 * This program is free software; you can redistribute it and/or       *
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

// JpgToUp1: pack a scan stored as one image per pattern into an EDAX .up1 file that IndexEBSD reads.
//
//   JpgToUp1 patterns.tar out.up1 count [threads]
//
// patterns.tar: an uncompressed tar whose entries are named <index>.jpg (any image stb_image reads:
//               jpg, png, bmp, tif is not supported), index = scan point in raster order (row * columns + column).
//               EMSphInx Remote writes it in this form from a folder of <scan>_x#y#.jpg files.
// count       : number of scan points; points without an image are written as black patterns
//
// Images are converted to 8 bit gray. Rows are written bottom-up as in EDAX files (IndexEBSD flips .up1
// patterns when reading them), so the patterns end up the way the images look.

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#define STB_IMAGE_IMPLEMENTATION
#define STBI_NO_HDR
#define STBI_NO_LINEAR
#define STBI_NO_PSD
#define STBI_NO_PIC
#define STBI_NO_PNM
#define STBI_NO_GIF
#include "stb/stb_image.h"

namespace {
	struct Entry {
		size_t index;
		std::vector<unsigned char> data;
	};

	//@brief: value of an octal tar header field
	size_t octal(char const * p, size_t n) {
		size_t v = 0;
		for(size_t i = 0; i < n && p[i]; i++) {
			if(p[i] >= '0' && p[i] <= '7') v = v * 8 + (p[i] - '0');
			else if(p[i] != ' ') break;
		}
		return v;
	}

	//@brief    : read the next regular file of a tar stream
	//@return   : false at the end of the archive
	bool nextFile(std::istream& is, std::string& name, std::vector<unsigned char>& data) {
		char hdr[512];
		while(is.read(hdr, 512)) {
			if(std::all_of(hdr, hdr + 512, [](char c){return c == 0;})) return false;//end of archive
			const size_t size = octal(hdr + 124, 12);
			const char type = hdr[156];
			const size_t padded = (size + 511) / 512 * 512;
			if(type == '0' || type == 0) {//regular file
				name.assign(hdr, strnlen(hdr, 100));
				if(0 == std::memcmp(hdr + 257, "ustar", 5) && hdr[345]) name = std::string(hdr + 345, strnlen(hdr + 345, 155)) + "/" + name;
				data.resize(size);
				if(!is.read((char*)data.data(), size)) throw std::runtime_error("tar file ends inside " + name);
				is.ignore(padded - size);
				return true;
			}
			is.ignore(padded);//directories, pax headers, ...
		}
		return false;
	}

	//@brief: scan index from an entry name like "dir/00001234.jpg"
	bool entryIndex(const std::string& name, size_t& idx) {
		const size_t slash = name.find_last_of('/');
		const std::string base = std::string::npos == slash ? name : name.substr(slash + 1);
		size_t i = 0;
		while(i < base.size() && std::isdigit((unsigned char)base[i])) ++i;
		if(0 == i || i == base.size() || base[i] != '.') return false;
		idx = std::strtoull(base.c_str(), NULL, 10);
		return true;
	}
}

int main(int argc, char* argv[]) {
	try {
		if(argc < 4) {
			std::cerr << "usage: " << argv[0] << " patterns.tar out.up1 count [threads]\n";
			return EXIT_FAILURE;
		}
		const std::string in(argv[1]), out(argv[2]);
		const size_t count = std::strtoull(argv[3], NULL, 10);
		size_t nThr = argc > 4 ? std::strtoull(argv[4], NULL, 10) : std::thread::hardware_concurrency();
		if(0 == nThr) nThr = 1;
		if(0 == count) throw std::runtime_error("count must be positive");

		std::ifstream is(in, std::ios::in | std::ios::binary);
		if(!is) throw std::runtime_error("couldn't open " + in);
		std::ofstream os(out + ".partial", std::ios::out | std::ios::binary);
		if(!os) throw std::runtime_error("couldn't create " + out);

		int w = 0, h = 0;
		size_t written = 0, found = 0, missing = 0;//next index to write, images placed, blank patterns written
		std::vector<unsigned char> blank;
		auto writeUntil = [&](const size_t idx) {//blank patterns for indices without an image
			while(written < idx && written < count) {
				os.write((char const*)blank.data(), blank.size());
				++written;
				++missing;
			}
		};

		const size_t batch = 4096;
		std::string name;
		std::vector<unsigned char> data;
		bool more = true;
		while(more) {
			//read a batch of compressed images
			std::vector<Entry> ents;
			while(ents.size() < batch && (more = nextFile(is, name, data))) {
				size_t idx;
				if(!entryIndex(name, idx)) continue;//not a pattern
				if(idx >= count) throw std::runtime_error(name + ": index beyond the scan size " + std::to_string(count));
				ents.push_back(Entry{idx, data});
			}
			if(ents.empty()) break;
			if(!std::is_sorted(ents.begin(), ents.end(), [](const Entry& a, const Entry& b){return a.index < b.index;})) {
				std::sort(ents.begin(), ents.end(), [](const Entry& a, const Entry& b){return a.index < b.index;});
			}
			if(ents.front().index < written) throw std::runtime_error("tar entries are not in scan order (or repeated) at " + std::to_string(ents.front().index));

			//size from the first image
			if(0 == w) {
				int c;
				if(!stbi_info_from_memory(ents.front().data.data(), (int)ents.front().data.size(), &w, &h, &c)) throw std::runtime_error("couldn't read the first image: " + std::string(stbi_failure_reason()));
				const int32_t hdr[4] = {1, w, h, 16};
				os.write((char const*)hdr, sizeof(hdr));
				blank.assign((size_t)w * h, 0);
				std::cout << "patterns: " << w << " x " << h << " px, " << count << " scan points" << std::endl;
			}

			//decode in parallel (gray, flipped to EDAX row order)
			const size_t px = (size_t)w * h;
			std::vector<unsigned char> pats(ents.size() * px);
			std::atomic<size_t> next(0);
			std::string err;
			std::atomic<bool> bad(false);
			auto work = [&]() {
				size_t i;
				while(!bad && (i = next++) < ents.size()) {
					int iw, ih, c;
					unsigned char* im = stbi_load_from_memory(ents[i].data.data(), (int)ents[i].data.size(), &iw, &ih, &c, 1);
					if(!im || iw != w || ih != h) {
						if(!bad.exchange(true)) err = "image " + std::to_string(ents[i].index) + (im ? " has a different size" : ": " + std::string(stbi_failure_reason()));
						if(im) stbi_image_free(im);
						return;
					}
					for(int r = 0; r < h; r++) std::memcpy(pats.data() + i * px + (size_t)r * w, im + (size_t)(h - 1 - r) * w, w);
					stbi_image_free(im);
				}
			};
			std::vector<std::thread> pool;
			for(size_t t = 0; t < std::min(nThr, ents.size()); t++) pool.emplace_back(work);
			for(std::thread& t : pool) t.join();
			if(bad) throw std::runtime_error(err);

			//write in scan order
			for(size_t i = 0; i < ents.size(); i++) {
				if(ents[i].index < written) throw std::runtime_error("image " + std::to_string(ents[i].index) + " appears twice");
				writeUntil(ents[i].index);
				os.write((char const*)pats.data() + i * px, px);
				++written;
				++found;
			}
			std::cout << "\r" << written << " of " << count << " patterns" << std::flush;
		}
		if(0 == w) throw std::runtime_error("no images (named <index>.jpg) in " + in);
		writeUntil(count);
		os.close();
		if(!os) throw std::runtime_error("failed writing " + out + " (is the disk or your quota full?)");
		if(std::rename((out + ".partial").c_str(), out.c_str())) throw std::runtime_error("couldn't rename " + out + ".partial");
		std::cout << "\nwrote " << out << ": " << found << " images";
		if(missing) std::cout << ", " << missing << " scan points without an image (written as black patterns)";
		std::cout << std::endl;
		return EXIT_SUCCESS;
	} catch (std::exception& e) {
		std::cerr << "\nerror: " << e.what() << std::endl;
		return EXIT_FAILURE;
	}
}
