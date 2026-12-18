#ifndef _EBSD_HEXGRID_H_
#define _EBSD_HEXGRID_H_

#include <algorithm>
#include <cstring>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <vector>

#include "modality/ebsd/pattern.hpp"

namespace emsphinx {

	namespace ebsd {

		//@brief     : points in a hex grid scan
		//@param odd : NCOLS_ODD  (points in rows 0, 2, 4, ...)
		//@param even: NCOLS_EVEN (points in rows 1, 3, 5, ...)
		//@param rows: NROWS
		inline size_t HexGridPoints(const size_t odd, const size_t even, const size_t rows) {return (rows / 2) * (odd + even) + (rows % 2) * odd;}

		//@brief: how the patterns of a hex grid scan are laid out in the pattern file
		//@note : EDAX/TSL .up1/.up2 files store a hex scan as a uniform raster: every row holds
		//        min(NCOLS_ODD, NCOLS_EVEN) patterns (the extra point of each long row has no pattern).
		//        Other writers keep every point (rows alternate between NCOLS_ODD and NCOLS_EVEN) or pad
		//        every row to the long row length.
		enum class HexLayout {
			Uniform,//every row holds min(odd, even) patterns: already a square grid (EDAX)
			Padded ,//every row holds max(odd, even) patterns: drop the last pattern of each row
			Packed ,//rows alternate between odd and even patterns: drop the extra point of each long row
		};

		//@brief     : layout of the patterns of a hex grid scan
		//@param num : patterns in the file
		//@param odd : NCOLS_ODD
		//@param even: NCOLS_EVEN
		//@param rows: NROWS
		//@return    : the layout whose size matches the file (Uniform when none matches exactly, e.g. a scan stopped early)
		inline HexLayout HexFileLayout(const size_t num, const size_t odd, const size_t even, const size_t rows) {
			const size_t lo = std::min(odd, even), hi = std::max(odd, even);
			if(num == lo * rows) return HexLayout::Uniform;
			if(num == HexGridPoints(odd, even, rows)) return HexLayout::Packed;
			if(num == hi * rows) return HexLayout::Padded;
			return HexLayout::Uniform;
		}

		//@brief     : number of complete scan rows a pattern file holds (scans that were stopped early)
		//@param num : patterns in the file
		//@param w   : scan width (square grid)
		//@param rows: scan rows
		//@param hex : {NCOLS_ODD, NCOLS_EVEN, NROWS} for a hex grid, zeros for a square grid
		//@return    : rows that are complete (rows if the file holds them all)
		inline size_t CompleteScanRows(const size_t num, const size_t w, const size_t rows, const int hex[3]) {
			if(hex[0] > 0) {
				switch(HexFileLayout(num, hex[0], hex[1], rows)) {
					case HexLayout::Packed: return rows;
					case HexLayout::Padded: return rows;
					case HexLayout::Uniform: {
						const size_t lo = std::min(hex[0], hex[1]);
						return std::min(rows, num / lo);
					}
				}
			}
			return w > 0 ? std::min(rows, num / w) : rows;
		}

		//@brief: patterns of another pattern file, renumbered (and some dropped) as they are read
		class RemappedPatternFile : public PatternFile {
			protected:
				std::shared_ptr<PatternFile> src;//underlying patterns

				//@brief   : wrap a pattern file
				//@param pat: underlying patterns
				//@param n  : number of patterns after remapping
				RemappedPatternFile(std::shared_ptr<PatternFile> pat, const size_t n) : src(pat) {
					setShape(src->width(), src->height(), src->pixelType());
					flp = src->flipY();
					setNum(n);
				}

			public:
				//@brief   : new index of a pattern
				//@param fi: index of the pattern in the underlying file
				//@return  : index in the scan, or -1 to drop the pattern
				virtual int64_t mapIndex(const size_t fi) const = 0;

				//@brief    : extract the next batch of patterns (remapped indices)
				//@param out: location to write
				//@param cnt: maximum number of patterns to extract
				//@return   : indices of the patterns extracted (empty when there are none left)
				//@note     : returns full batches like the other pattern files (callers count batches)
				std::vector<size_t> extract(char * const out, const size_t cnt) const {
					std::lock_guard<std::mutex> lock(mut);//consecutive source batches for one output batch
					const size_t bytes = imBytes();
					std::vector<size_t> kept;
					while(kept.size() < cnt) {
						char * const dst = out + kept.size() * bytes;
						const std::vector<size_t> idx = src->extract(dst, cnt - kept.size());
						if(idx.empty()) break;//no patterns left
						const size_t start = kept.size();
						for(size_t i = 0; i < idx.size(); i++) {
							const int64_t ni = mapIndex(idx[i]);
							if(ni < 0) continue;//dropped
							const size_t slot = kept.size() - start;
							if(slot != i) std::memmove(dst + slot * bytes, dst + i * bytes, bytes);
							kept.push_back((size_t)ni);
						}
					}
					return kept;
				}

				virtual ~RemappedPatternFile() {}
		};

		//@brief: only the first n patterns of a file (one with more patterns than the scan has points)
		//@note : indexing reads every pattern a file offers and would write past the end of the scan
		class FirstPatternsFile : public RemappedPatternFile {
			public:
				FirstPatternsFile(std::shared_ptr<PatternFile> pat, const size_t n) : RemappedPatternFile(pat, n) {}
				int64_t mapIndex(const size_t fi) const {return fi < numPat() ? (int64_t)fi : -1;}
		};

		//@brief: present the patterns of a hexagonal-grid scan as a square grid
		//@note : TSL/EDAX hex scans alternate between rows of nOdd and nEven points (row 0 has nOdd).
		//        The square grid keeps the first min(nOdd, nEven) points of every row and drops the
		//        extra one at the end of each long row: the usual nearest-neighbour hex -> square
		//        conversion, with the scan step along y equal to the hex row spacing.
		class HexGridPatternFile : public RemappedPatternFile {
			size_t nOdd;//points in even rows (0, 2, 4, ...)
			size_t nEvn;//points in odd  rows (1, 3, 5, ...)
			size_t nRow;//number of rows
			size_t sqW ;//width of the square grid

			public:
				//@brief     : wrap a pattern file
				//@param pat : patterns in hex grid order
				//@param odd : NCOLS_ODD  (points in rows 0, 2, 4, ...)
				//@param even: NCOLS_EVEN (points in rows 1, 3, 5, ...)
				//@param rows: NROWS
				HexGridPatternFile(std::shared_ptr<PatternFile> pat, const size_t odd, const size_t even, const size_t rows) :
					RemappedPatternFile(pat, std::min(odd, even) * rows), nOdd(odd), nEvn(even), nRow(rows), sqW(std::min(odd, even)) {
					if(0 == odd || 0 == even || 0 == rows) throw std::runtime_error("hex grid needs NCOLS_ODD, NCOLS_EVEN and NROWS > 0");
				}

				//@brief : number of hex grid points the patterns must cover
				size_t hexPoints() const {return HexGridPoints(nOdd, nEvn, nRow);}

				//@brief    : square grid index of a pattern in hex order
				//@param fi : index of the pattern in the file
				//@return   : index in the square grid, or -1 if the pattern is dropped
				int64_t mapIndex(const size_t fi) const {
					const size_t pair = fi / (nOdd + nEvn);
					const size_t rem  = fi % (nOdd + nEvn);
					const size_t row  = 2 * pair + (rem < nOdd ? 0 : 1);
					const size_t col  = rem < nOdd ? rem : rem - nOdd;
					if(row >= nRow || col >= sqW) return -1;
					return (int64_t)(row * sqW + col);
				}
		};

		//@brief: rows stored with a fixed stride, keep the first w patterns of each row
		class StridedPatternFile : public RemappedPatternFile {
			size_t strd;//patterns per row in the file
			size_t sqW ;//patterns kept per row
			size_t nRow;//number of rows
			public:
				StridedPatternFile(std::shared_ptr<PatternFile> pat, const size_t stride, const size_t w, const size_t rows) :
					RemappedPatternFile(pat, w * rows), strd(stride), sqW(w), nRow(rows) {}
				int64_t mapIndex(const size_t fi) const {
					const size_t row = fi / strd, col = fi % strd;
					if(row >= nRow || col >= sqW) return -1;
					return (int64_t)(row * sqW + col);
				}
		};

		//@brief     : open the patterns of a scan, as a square grid
		//@param name: pattern file
		//@param aux : dataset name (hdf5)
		//@param px  : pattern width
		//@param py  : pattern height
		//@param hex : {NCOLS_ODD, NCOLS_EVEN, NROWS} for a hexagonal grid scan, zeros for a square grid
		//@param pts : scan points (square grid), the patterns past these are not read
		//@return    : the patterns
		inline std::shared_ptr<PatternFile> OpenScanPatterns(const std::string& name, const std::string& aux, const size_t px, const size_t py, const int hex[3], const size_t pts) {
			std::shared_ptr<PatternFile> pat = PatternFile::Read(name, aux, px, py);
			if(hex[0] <= 0) {
				if(pts > 0 && pat->numPat() > pts) return std::make_shared<FirstPatternsFile>(pat, pts);
				return pat;
			}
			const size_t lo = std::min(hex[0], hex[1]), hi = std::max(hex[0], hex[1]);
			switch(HexFileLayout(pat->numPat(), hex[0], hex[1], hex[2])) {
				case HexLayout::Packed: return std::make_shared<HexGridPatternFile>(pat, hex[0], hex[1], hex[2]);
				case HexLayout::Padded: return std::make_shared<StridedPatternFile>(pat, hi, lo, hex[2]);
				case HexLayout::Uniform: break;
			}
			if(pat->numPat() < lo * (size_t)hex[2]) throw std::runtime_error("the pattern file has " + std::to_string(pat->numPat()) + " patterns but the hex grid scan needs " + std::to_string(lo * (size_t)hex[2]) + " (" + std::to_string(hex[2]) + " rows of " + std::to_string(lo) + ")");
			if(pat->numPat() > lo * (size_t)hex[2]) return std::make_shared<FirstPatternsFile>(pat, lo * (size_t)hex[2]);
			return pat;//already a square grid
		}

	}//ebsd

}//emsphinx

#endif//_EBSD_HEXGRID_H_
