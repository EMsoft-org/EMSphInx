# Local previews for EMSphInx Remote (standard library only, so the app still needs nothing but Python):
#  - an IPF-Z map of a scan from the orientations in its .ang file (cubic symmetry coloring),
#  - one pattern from an EDAX .up1/.up2 file, raw and with EMSphInx's preprocessing applied:
#    NPAR / NLPAR neighbor averaging, circular mask, Gaussian background subtraction and adaptive histogram
#    equalization, following include/modality/ebsd/nlpar.hpp, include/util/gaussian.hpp and include/util/ahe.hpp.
# Large patterns are binned to at most PREVIEW_PX pixels a side first, so the preview stays quick in pure Python.

import base64
import math
import operator
import os
import struct
import zlib

PREVIEW_PX = 160


################################################################################
#                                     png                                      #
################################################################################

def _png(w, h, rows, color):
	def chunk(t, d):
		c = struct.pack(">I", len(d)) + t + d
		return c + struct.pack(">I", zlib.crc32(t + d) & 0xffffffff)
	raw = b"".join(b"\x00" + r for r in rows)
	ihdr = struct.pack(">IIBBBBB", w, h, 8, 2 if color else 0, 0, 0, 0)
	data = b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", zlib.compress(raw, 6)) + chunk(b"IEND", b"")
	return "data:image/png;base64," + base64.b64encode(data).decode()


def png_gray(w, h, vals):
	"""PNG data URL of a gray image from any numbers (scaled min..max to 0..255)."""
	lo, hi = min(vals), max(vals)
	s = 255.0 / (hi - lo) if hi > lo else 0
	px = bytes(int((v - lo) * s + 0.5) for v in vals)
	return _png(w, h, [px[j * w:(j + 1) * w] for j in range(h)], False)


################################################################################
#                                   IPF map                                    #
################################################################################

def _bary(corners):
	"""Inverse of the matrix with the triangle corners as columns (for barycentric weights)."""
	(a1, a2, a3), (b1, b2, b3), (c1, c2, c3) = corners
	m = [[a1, b1, c1], [a2, b2, c2], [a3, b3, c3]]
	det = (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
		   + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
	inv = [[(m[(r + 1) % 3][(c + 1) % 3] * m[(r + 2) % 3][(c + 2) % 3] - m[(r + 1) % 3][(c + 2) % 3] * m[(r + 2) % 3][(c + 1) % 3]) / det
			for r in range(3)] for c in range(3)]
	return inv


_R2, _R3 = 1 / math.sqrt(2), 1 / math.sqrt(3)
# standard (TSL / EDAX) IPF color keys: corners colored red, green, blue
_CUBIC = _bary([(0, 0, 1), (_R2, 0, _R2), (_R3, _R3, _R3)])            # [001] [101] [111]
_HEX = _bary([(0, 0, 1), (1, 0, 0), (math.sqrt(3) / 2, 0.5, 0)])       # [0001] [2-1-10] [10-10] (x || a1)


def _color(inv, d):
	w = [max(0.0, sum(inv[r][c] * d[c] for c in range(3))) for r in range(3)]
	m = max(w) or 1
	return tuple(int(255 * math.sqrt(x / m) + 0.5) for x in w)


def sample_z(phi1, Phi, phi2):
	"""Sample Z in the crystal frame (third column of the passive Bunge rotation matrix)."""
	s = math.sin(Phi)
	return math.sin(phi2) * s, math.cos(phi2) * s, math.cos(Phi)


def ipf_cubic(phi1, Phi, phi2):
	"""IPF-Z color for cubic (m-3m) symmetry from Bunge Euler angles in radians."""
	a, b, c = sorted(abs(v) for v in sample_z(phi1, Phi, phi2))
	return _color(_CUBIC, (b, a, c))


def ipf_hex(phi1, Phi, phi2):
	"""IPF-Z color for hexagonal (6/mmm) symmetry, crystal x along a1 = [2-1-10] (EDAX .ang convention)."""
	x, y, z = sample_z(phi1, Phi, phi2)
	al = math.degrees(math.atan2(y, x)) % 60.0
	if al > 30:
		al = 60 - al
	r, al = math.hypot(x, y), math.radians(al)
	return _color(_HEX, (r * math.cos(al), r * math.sin(al), abs(z)))


# EDAX .ang 'Symmetry' (Laue group) codes
SYMMETRY = {43: ("cubic", ipf_cubic), 23: ("cubic (low)", ipf_cubic), 62: ("hexagonal", ipf_hex), 6: ("hexagonal (low)", ipf_hex),
			32: ("trigonal", ipf_hex), 3: ("trigonal (low)", ipf_hex)}
PHASE_COLORS = [(230, 60, 60), (60, 120, 230), (60, 190, 90), (240, 190, 40), (170, 80, 200), (40, 200, 210)]


def ang_phases(path):
	"""Phases listed in a .ang header: {number: {"name", "symmetry"}}."""
	phases, cur = {}, None
	with open(path, "r", errors="replace") as f:
		for line in f:
			if not line.startswith("#"):
				break
			p = line[1:].replace(":", " ").split()
			if len(p) >= 2 and p[0].lower() == "phase":
				try:
					cur = int(p[1])
					phases[cur] = {"name": "phase %d" % cur, "symmetry": 43}
				except ValueError:
					pass
			elif cur is not None and len(p) >= 2 and p[0].lower() == "materialname":
				phases[cur]["name"] = " ".join(p[1:])
			elif cur is not None and len(p) >= 2 and p[0].lower() == "symmetry":
				try:
					phases[cur]["symmetry"] = int(p[1])
				except ValueError:
					pass
	return phases


_IPF_CACHE = {}


def ipf_map(ang_path, hdr):
	"""IPF-Z and phase maps of a .ang scan: {image, phasemap, phases, width, height}. hdr is the app's parsed .ang header."""
	key = (ang_path, os.path.getmtime(ang_path))
	if key in _IPF_CACHE:
		return _IPF_CACHE[key]
	hexg = hdr.get("grid") == "HexGrid" and hdr.get("cols_even")
	cols = max(hdr.get("cols", 0), hdr.get("cols_even", 0) if hexg else 0)
	rows = hdr.get("rows", 0)
	dx = hdr.get("xstep") or 1.0
	dy = hdr.get("ystep") or dx
	if not cols or not rows:
		raise RuntimeError("the .ang header has no scan size")
	phases = ang_phases(ang_path) or {1: {"name": "phase 1", "symmetry": 43}}
	nums = sorted(phases)
	color_fn = {n: SYMMETRY.get(phases[n]["symmetry"], ("other (shown as cubic)", ipf_cubic))[1] for n in nums}
	count = dict.fromkeys(nums, 0)
	px = bytearray(cols * rows * 3)
	ph = bytearray(cols * rows * 3)
	with open(ang_path, "r", errors="replace") as f:
		x0 = y0 = None
		for line in f:
			if line.startswith("#"):
				continue
			p = line.split()
			if len(p) < 7:
				continue
			try:
				e1, e2, e3, x, y, ci = float(p[0]), float(p[1]), float(p[2]), float(p[3]), float(p[4]), float(p[6])
				num = int(float(p[7])) if len(p) > 7 else nums[0]
			except ValueError:
				continue
			if x0 is None:
				x0, y0 = x, y
			j = int(round((y - y0) / dy))
			i = int((x - x0) / dx + 1e-3) if hexg else int(round((x - x0) / dx))
			if not (0 <= i < cols and 0 <= j < rows):
				continue
			if ci < 0 or (e1 == 4 * math.pi and e2 == 4 * math.pi):  # EDAX marks unindexed points like this
				continue
			if num not in color_fn:
				if len(nums) == 1:  # single phase files often use 0
					num = nums[0]
				else:
					continue
			k = 3 * (j * cols + i)
			px[k:k + 3] = bytes(color_fn[num](e1, e2, e3))
			ph[k:k + 3] = bytes(PHASE_COLORS[nums.index(num) % len(PHASE_COLORS)])
			count[num] += 1
	tot = sum(count.values()) or 1
	img = lambda b: _png(cols, rows, [bytes(b[3 * cols * j:3 * cols * (j + 1)]) for j in range(rows)], True)
	legend = [{"num": n, "name": phases[n]["name"], "symmetry": SYMMETRY.get(phases[n]["symmetry"], ("other (shown as cubic)",))[0],
			   "color": "rgb(%d,%d,%d)" % PHASE_COLORS[nums.index(n) % len(PHASE_COLORS)], "fraction": count[n] / float(tot)} for n in nums]
	res = {"image": img(px), "phasemap": img(ph), "phases": legend, "width": cols, "height": rows}
	_IPF_CACHE.clear()
	_IPF_CACHE[key] = res
	return res


################################################################################
#                                   patterns                                   #
################################################################################

def up_info(path):
	ext = os.path.splitext(path)[1].lower()
	if ext not in (".up1", ".up2"):
		raise RuntimeError("the pattern preview reads EDAX .up1 / .up2 files only")
	with open(path, "rb") as f:
		ver, w, h, off = struct.unpack("<4i", f.read(16))
	bpp = 1 if ext == ".up1" else 2
	return w, h, off, bpp, (os.path.getsize(path) - off) // (w * h * bpp)


def read_pattern(f, info, idx):
	w, h, off, bpp, count = info
	f.seek(off + idx * w * h * bpp)
	d = f.read(w * h * bpp)
	return list(d) if bpp == 1 else list(struct.unpack("<%dH" % (w * h), d))


def bin_pattern(p, w, h, k):
	"""Block average k x k pixels (k == 1: unchanged)."""
	if k == 1:
		return [float(v) for v in p]
	bw, bh = w // k, h // k
	out = [0.0] * (bw * bh)
	kk = 1.0 / (k * k)
	for j in range(bh):
		for dj in range(k):
			row = (j * k + dj) * w
			for i in range(bw):
				s = row + i * k
				out[j * bw + i] += sum(p[s:s + k])
	return [v * kk for v in out]


def dist2(a, b):
	d = list(map(operator.sub, a, b))
	return sum(map(operator.mul, d, d))


def average(load, x, y, scan_w, scan_h, mode, r, lam):
	"""NPAR / NLPAR average of the pattern at (x, y) (see nlpar.hpp); load(x, y) returns a pattern."""
	cache = {}

	def get(i, j):
		if (i, j) not in cache:
			cache[(i, j)] = load(i, j)
		return cache[(i, j)]

	inside = lambda i, j: 0 <= i < scan_w and 0 <= j < scan_h
	pi = get(x, y)
	n = len(pi)
	sig2 = {}

	def sigma2(i, j):  # noise estimate from the 8 nearest neighbors
		if (i, j) not in sig2:
			p = get(i, j)
			best = min((dist2(p, get(i + a, j + b)) for a in (-1, 0, 1) for b in (-1, 0, 1)
						if (a or b) and inside(i + a, j + b)), default=None)
			sig2[(i, j)] = 0.0 if best is None else best / (2 * n)
		return sig2[(i, j)]

	acc = [0.0] * n
	wtot = 0.0
	sq2n, lam2 = math.sqrt(2.0 * n), lam * lam
	for b in range(-r, r + 1):
		for a in range(-r, r + 1):
			i, j = x + a, y + b
			if not inside(i, j):
				continue
			pj = get(i, j)
			w = 1.0
			if mode == "nlpar" and (a or b):
				s2 = sigma2(x, y) + sigma2(i, j)
				d2 = dist2(pi, pj)
				if s2 > 0:
					w = math.exp(-max((d2 - n * s2) / (s2 * sq2n), 0.0) / lam2)
				else:
					w = 0.0 if d2 > 0 else 1.0
				if w < 1e-6:
					continue
			acc = [s + w * v for s, v in zip(acc, pj)]
			wtot += w
	return [v / wtot for v in acc], wtot


def circ_mask(w, h, r):
	w2, h2, rr = w // 2, h // 2, r * r
	return [1 if (i - w2) ** 2 + (j - h2) ** 2 <= rr else 0 for j in range(h) for i in range(w)]


def _gauss_fit(y):
	"""Least squares fit of c * exp(-(x-a)^2 / b) (gaussian.hpp Model::fit); None if it fails."""
	n = len(y)
	if n < 3:
		return None
	c = max(y)
	if c <= 0:
		return None
	a = float(y.index(c))
	xy = y2 = 0.0
	for i, v in enumerate(y):
		yc = v / c
		if yc > 0:
			yi = math.log(yc)
			y2 += yi * yi
			xy -= yi * (a - i) ** 2
	if y2 == 0:
		return None
	b = xy / y2
	ss_prev, metric_prev = 0.0, float("inf")
	for _ in range(50):
		if b == 0:
			return None
		jtj = [[0.0] * 3 for _ in range(3)]
		jtr = [0.0] * 3
		ss = 0.0
		for i, v in enumerate(y):
			dx = a - i
			dxb = dx / b
			dfdc = math.exp(max(-dx * dxb, -700))
			fx = c * dfdc
			fxb = fx * dxb
			g = (-2 * fxb, fxb * dxb, dfdc)
			ri = v - fx
			for p in range(3):
				jtr[p] += ri * g[p]
				for q in range(3):
					jtj[p][q] += g[p] * g[q]
			ss += ri * ri
		step = _solve3(jtj, jtr)
		if step is None:
			return None
		a, b, c = a + step[0], b + step[1], c + step[2]
		metric = abs((ss_prev - ss) / ss) if ss else 0.0
		if metric >= metric_prev and metric < 1e-4:
			return a, b, c
		metric_prev, ss_prev = metric, ss
	return None


def _solve3(m, v):
	m = [row[:] + [v[i]] for i, row in enumerate(m)]
	for k in range(3):
		piv = max(range(k, 3), key=lambda r: abs(m[r][k]))
		if abs(m[piv][k]) < 1e-300:
			return None
		m[k], m[piv] = m[piv], m[k]
		for r in range(k + 1, 3):
			f = m[r][k] / m[k][k]
			for c in range(k, 4):
				m[r][c] -= f * m[k][c]
	x = [0.0] * 3
	for k in (2, 1, 0):
		x[k] = (m[k][3] - sum(m[k][c] * x[c] for c in range(k + 1, 3))) / m[k][k]
	return x


def bckg_subtract(im, w, h, msk):
	"""Gaussian background subtraction (gaussian.hpp BckgSub2D fit + out of place subtract)."""
	rmax = [im[0]] * h
	cmax = [im[0]] * w
	for j in range(h):
		for i in range(w):
			k = j * w + i
			if msk[k]:
				v = im[k]
				if v > rmax[j]:
					rmax[j] = v
				if v > cmax[i]:
					cmax[i] = v
	fits = []
	for prof in (cmax, rmax):
		f = _gauss_fit(prof[1:-1])
		if f is None or not (f[1] > 0):
			f = (len(prof) / 2.0, float("inf"), sum(prof) / len(prof))  # flat
		fits.append(f)
	(ax, bx, cx), (ay, by, cy) = fits
	c = max(cx, cy)
	gx = [c * (math.exp(-((ax - i) ** 2) / bx) if bx != float("inf") else 1.0) for i in range(w)]
	gy = [(math.exp(-((ay - j) ** 2) / by) if by != float("inf") else 1.0) for j in range(h)]
	return [(im[j * w + i] - gy[j] * gx[i]) if msk[j * w + i] else 0.0 for j in range(h) for i in range(w)]


def to8bit(im):
	lo, hi = min(im), max(im)
	f = 255.0 / (hi - lo) if hi > lo else 0
	return [int(f * (v - lo) + 0.5) for v in im]


def ahe(im8, w, h, n, msk):
	"""Adaptive histogram equalization with n x n tiles (ahe.hpp)."""
	def mids(size, cnt):
		t = size / cnt
		bounds, m = [], []
		for k in range(cnt):
			mid = t * k + t / 2
			lo, hi = max(mid - t * 0.5, 0), min(mid + t * 0.5, size)
			bounds.append((int(round(lo)), int(round(hi))))
			m.append(int(round(mid)))
		return bounds, m

	xb, xm = mids(w, n)
	yb, ym = mids(h, n)
	cdfs = []
	for (jS, jE) in yb:
		for (iS, iE) in xb:
			hist = [0] * 256
			for j in range(jS, jE):
				row = j * w
				for i in range(iS, iE):
					if msk is None or msk[row + i]:
						hist[im8[row + i]] += 1
			if not any(hist):
				hist = [1] * 256
			s, cdf = 0, []
			for v in hist:
				s += v
				cdf.append(s)
			nrm = 255.0 / cdf[-1]
			cdfs.append([v * nrm for v in cdf])

	def interp(mid, size):
		out = []
		for p in range(size):
			u = next((k for k, m in enumerate(mid) if m > p), len(mid))
			if u == len(mid):
				out.append((len(mid) - 1, len(mid) - 1, 0.5, 0.5))
			elif u == 0:
				out.append((0, 0, 0.5, 0.5))
			else:
				f = (p - mid[u - 1]) / float(mid[u] - mid[u - 1])
				out.append((u - 1, u, 1 - f, f))
		return out

	ix, iy = interp(xm, w), interp(ym, h)
	out = [0.0] * (w * h)
	for j, (jl, ju, jc, jf) in enumerate(iy):
		for i, (il, iu, ic, if_) in enumerate(ix):
			v = im8[j * w + i]
			out[j * w + i] = (cdfs[jl * n + il][v] * jc * ic + cdfs[jl * n + iu][v] * jc * if_ +
							  cdfs[ju * n + il][v] * jf * ic + cdfs[ju * n + iu][v] * jf * if_)
	return out


def process(im, w, h, circ_r, bkg, nreg):
	"""EMSphInx pattern processing (imprc.hpp PatternProcessor::process)."""
	msk = circ_mask(w, h, circ_r) if circ_r is not None else None
	if bkg:
		buf = bckg_subtract(im, w, h, msk or [1] * (w * h))
		if nreg > 0:
			buf = ahe(to8bit(buf), w, h, nreg, msk)
	elif nreg > 0:
		buf = ahe(to8bit(im), w, h, nreg, msk)
	else:
		buf = list(im)
	return buf


def pattern_preview(pat_path, x, y, scan_w, scan_h, opts):
	"""Raw and processed pattern at scan point (x, y) as PNG data URLs.

	scan_w / scan_h: patterns per row / rows in the file. opts: circmask (-1 none, 0 largest circle, r px),
	gausbckg, nregions, average (none / npar / nlpar), avg_radius, nlpar_lambda."""
	info = up_info(pat_path)
	w, h, off, bpp, count = info
	if not scan_w:
		scan_w, scan_h = count, 1
	with open(pat_path, "rb") as f:
		return _preview(lambda idx: read_pattern(f, info, idx) if idx < count else None, w, h, x, y, scan_w, scan_h, opts)


def pattern_preview_images(folder, imap, w, h, x, y, scan_w, scan_h, opts):
	"""Same as pattern_preview for a folder of images; imap: {scan index: file name}."""
	import jpgscan

	def load(idx):
		if idx not in imap:
			return None
		px, size = jpgscan.load_gray(os.path.join(folder, imap[idx]))
		return px if size == (w, h) else None
	idx = y * scan_w + x
	if idx not in imap:
		near = sorted(imap)[:3]
		raise RuntimeError("no image for point (%d, %d): %d of the %d scan points have an image%s" % (
			x, y, len(imap), scan_w * scan_h, (" (e.g. %s is point %d)" % (imap[near[0]], near[0])) if near else ""))
	px, size = jpgscan.load_gray(os.path.join(folder, imap[idx]))
	if size != (w, h):
		raise RuntimeError("%s is %d x %d px, the first image %d x %d" % (imap[idx], size[0], size[1], w, h))
	return _preview(load, w, h, x, y, scan_w, scan_h, opts)


def _preview(read, w, h, x, y, scan_w, scan_h, opts):
	"""read(scan index) -> pattern pixels, or None where there is no pattern."""
	if not (0 <= x < scan_w and 0 <= y < scan_h) or read(y * scan_w + x) is None:
		raise RuntimeError("no pattern at point (%d, %d)" % (x, y))
	k = max(1, int(math.ceil(max(w, h) / float(PREVIEW_PX))))
	bw, bh = w // k, h // k
	center = y * scan_w + x

	def load(i, j):
		p = read(j * scan_w + i)
		return bin_pattern(p if p is not None else read(center), w, h, k)
	raw = load(x, y)
	mode = opts.get("average", "none")
	note = []
	if mode in ("npar", "nlpar"):
		r = max(1, int(opts.get("avg_radius") or 1))
		avg, wt = average(load, x, y, scan_w, scan_h, mode, r, float(opts.get("nlpar_lambda") or 0.7))
		note.append("%s %dx%d, neighbor weight %.1f of %d" % (mode.upper(), 2 * r + 1, 2 * r + 1, wt, (2 * r + 1) ** 2))
	else:
		avg = raw
	cm = int(opts.get("circmask", -1))
	circ_r = None if cm < 0 else (min(bw, bh) // 2 if cm == 0 else max(1, cm // k))
	out = process(avg, bw, bh, circ_r, bool(opts.get("gausbckg")), int(opts.get("nregions") or 0))
	if k > 1:
		note.append("shown binned %dx%d (%d x %d px)" % (k, k, bw, bh))
	return {"raw": png_gray(bw, bh, raw), "processed": png_gray(bw, bh, out), "width": bw, "height": bh,
			"index": center, "note": ", ".join(note)}
