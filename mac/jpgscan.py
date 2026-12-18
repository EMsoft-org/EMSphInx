# Scans stored as one image per pattern: a folder named like the scan, holding <scan>_x#y#.jpg files
# (x, y: the pattern's column and row in the scan, or its position in microns).
#
# For upload the images are packed, in scan order, into one uncompressed .tar whose entries are named
# <index>.jpg: one large file uploads far faster than 100 000 small ones and resumes like any other upload.
# On the cluster, JpgToUp1 (programs/jpg_to_up1.cpp) decodes that tar into an EDAX .up1 for IndexEBSD.

import os
import re
import struct
import tarfile
import time

IMAGE_EXTS = (".jpg", ".jpeg", ".png", ".bmp")
NAME_RE = re.compile(r"_x(-?\d+(?:\.\d+)?)y(-?\d+(?:\.\d+)?)\.(?:jpe?g|png|bmp)$", re.I)

_CACHE = {}


def list_images(folder):
	"""{(x, y): file name} of the pattern images in a folder (x, y as written in the names)."""
	key = (folder, os.path.getmtime(folder))
	if key in _CACHE:
		return _CACHE[key]
	out = {}
	with os.scandir(folder) as it:
		for e in it:
			m = NAME_RE.search(e.name)
			if m and e.is_file():
				out[(float(m.group(1)), float(m.group(2)))] = e.name
	_CACHE.clear()
	_CACHE[key] = out
	return out


def is_image_folder(path):
	if not os.path.isdir(path):
		return False
	with os.scandir(path) as it:
		for n, e in enumerate(it):
			if NAME_RE.search(e.name):
				return True
			if n > 2000:  # a large folder of something else
				return False
	return False


def image_size(path):
	"""(width, height) of a JPEG (from its frame header), PNG or BMP without decoding it."""
	with open(path, "rb") as f:
		head = f.read(32)
		if head[:8] == b"\x89PNG\r\n\x1a\n":
			return struct.unpack(">II", head[16:24])
		if head[:2] == b"BM":
			w, h = struct.unpack("<ii", head[18:26])
			return w, abs(h)
		if head[:2] != b"\xff\xd8":
			raise RuntimeError("not a JPEG image: " + path)
		f.seek(2)
		while True:
			b = f.read(1)
			while b and b != b"\xff":
				b = f.read(1)
			while b == b"\xff":
				b = f.read(1)
			if not b:
				raise RuntimeError("no frame header in " + path)
			marker = b[0]
			if marker in (0xD8, 0x01) or 0xD0 <= marker <= 0xD7:
				continue
			n = struct.unpack(">H", f.read(2))[0]
			if 0xC0 <= marker <= 0xCF and marker not in (0xC4, 0xC8, 0xCC):  # start of frame
				h, w = struct.unpack(">xHH", f.read(5))
				return w, h
			f.seek(n - 2, 1)


def folder_info(folder):
	"""Pattern size and image count of an image folder."""
	imgs = list_images(folder)
	if not imgs:
		raise RuntimeError("no pattern images named <scan>_x#y#.jpg in " + folder)
	first = os.path.join(folder, next(iter(imgs.values())))
	w, h = image_size(first)
	xs = sorted({x for x, y in imgs})
	ys = sorted({y for x, y in imgs})
	return {"format": "image folder", "width": w, "height": h, "count": len(imgs), "images": True,
			"xrange": [xs[0], xs[-1]], "yrange": [ys[0], ys[-1]], "bytes": len(imgs) * os.path.getsize(first)}


def index_map(folder, cols, rows, xstep=None, ystep=None, hexgrid=False):
	"""{scan index: file name}. cols: patterns per row (hex: the shorter rows). Names hold column / row numbers,
	or positions in microns (then divided by the step size)."""
	imgs = list_images(folder)
	if not imgs:
		raise RuntimeError("no pattern images named <scan>_x#y#.jpg in " + folder)
	ints = all(x == int(x) and y == int(y) for x, y in imgs)
	mx, my = max(x for x, y in imgs), max(y for x, y in imgs)
	nx, ny = len({x for x, y in imgs}), len({y for x, y in imgs})
	# column / row numbers: whole numbers counting up one by one (micron positions on a whole-micron step
	# that isn't 1 skip numbers, e.g. 0, 2, 4)
	as_index = ints and mx <= cols and my < rows and nx >= 0.9 * (mx + 1) and ny >= 0.9 * (my + 1)
	if ints and xstep and abs(xstep - 1) < 1e-9 and abs((ystep or xstep) - 1) < 1e-9 and not hexgrid:
		as_index = True  # 1 micron square steps: positions and numbers are the same
	if not as_index and not xstep:
		raise RuntimeError("the image names look like positions in microns: the step size is needed (choose the .ang / .osc)")
	x0, y0 = min(x for x, y in imgs), min(y for x, y in imgs)  # scan origin (usually 0, 0)
	if as_index:
		out = {}
		for (x, y), f in imgs.items():
			i, j = int(x), int(y)
			if 0 <= i < cols and 0 <= j < rows:
				out[j * cols + i] = f
		if not out:
			raise RuntimeError("none of the image names fit the scan size %d x %d" % (cols, rows))
		return out, "column / row numbers"
	ys = ystep or xstep
	best = None
	# positions in microns, or in 0.1 / 0.01 / 0.001 micron units (often cut to whole numbers)
	for unit, label in ((1.0, "microns"), (0.1, "0.1 microns"), (0.01, "0.01 microns"), (0.001, "nanometers")):
		out, fit = {}, 0
		for (x, y), f in imgs.items():
			fj = (y - y0) * unit / ys
			j = int(round(fj))
			off = xstep / 2 if hexgrid and j % 2 else 0  # hex: every other row starts half a step in
			fi = ((x - x0) * unit - off) / xstep
			i = int(round(fi))
			if abs(fi - i) < 0.3 and abs(fj - j) < 0.3:
				fit += 1
				if 0 <= i < cols and 0 <= j < rows:
					out[j * cols + i] = f
		if best is None or (fit, len(out)) > (best[0], len(best[1])):
			best = (fit, out, label)
	if not best[1]:
		raise RuntimeError("none of the image names fit the scan size %d x %d" % (cols, rows))
	return best[1], "positions in " + best[2]


def pack(folder, imap, dest, log=None):
	"""Write the images to an uncompressed tar in scan order (entries <index>.jpg). Returns its size."""
	tmp = dest + ".partial"
	t0 = last = time.time()
	n = len(imap)
	with tarfile.open(tmp, "w", format=tarfile.USTAR_FORMAT) as tar:
		for k, idx in enumerate(sorted(imap)):
			src = os.path.join(folder, imap[idx])
			ti = tarfile.TarInfo("%09d%s" % (idx, os.path.splitext(src)[1].lower()))
			ti.size = os.path.getsize(src)
			ti.mtime = 0
			with open(src, "rb") as f:
				tar.addfile(ti, f)
			if log and time.time() - last > 2:
				last = time.time()
				log("packing images: %d of %d (%d%%)" % (k + 1, n, 100 * (k + 1) // n), update=True)
	os.replace(tmp, dest)
	if log:
		log("packed %d images into one file in %.0f s (%.1f MB)" % (n, time.time() - t0, os.path.getsize(dest) / 1e6))
	return os.path.getsize(dest)


def load_gray(path):
	"""Pixels of one image as a list of gray values (needs Pillow, only for the local preview)."""
	try:
		from PIL import Image
	except ImportError:
		raise RuntimeError("the preview of image folders needs Pillow on this computer: run  py -m pip install pillow  "
						   "(indexing doesn't need it)")
	with Image.open(path) as im:
		im = im.convert("L")
		return list(im.tobytes()), im.size
