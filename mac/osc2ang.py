"""Convert an EDAX/TSL OIM ``.osc`` scan to a text ``.ang`` file (standard library only).

Port of tools/osc2ang.py from the DI-CUDA repository, which was worked out from and
checked against two OIM-exported OSC/ANG pairs (OIM ANG ``VERSION 7``): a single-phase
square-grid scan with an older phase layout, and a two-phase hex-grid scan with the
newer layout that stores atoms and Hall symbols. For both, that converter's .ang is
byte-identical to OIM's own export; this port writes the same bytes as that converter
without needing numpy.

Usage::

    python3 osc2ang.py scan.osc [scan.ang]
"""
import argparse
import struct
import sys
from array import array
from pathlib import Path

MARKER = bytes([0xB9, 0x0B, 0xEF, 0xFF])

# Scan header fields (absolute offsets, float32).
PATTERN_CENTER = 1860          # x*, y*, z*, working distance
CAMERA_ELEVATION = 1964
CAMERA_AZIMUTH = 1968
SAMPLE_TILT = 1972

COLUMNS = ('phi1', 'PHI', 'phi2', 'x', 'y', 'IQ', 'CI', 'Phase index', 'SEM', 'Fit',
           'PRIAS Bottom Strip', 'PRIAS Center Square', 'PRIAS Top Strip', 'Custom Value')
UNITS = ('radians', 'radians', 'radians', 'microns', 'microns', '', '', '', '', 'degrees',
         '', '', '', '')
FORMATS = ('%9.5f', '%9.5f', '%9.5f', '%12.5f', '%12.5f', '%6.1f', '%6.3f', '%2d', '%6d',
           '%6.3f', '%9.6f', '%9.6f', '%9.6f', '%9.6f')

# OIM point-group IDs run 100-131 through the 32 crystallographic point groups
# in International Tables order (1, -1, 2, m, 2/m, ..., 432, -43m, m-3m). The ANG
# "Symmetry" line uses the TSL Laue-class code. Newer OSC files store the point
# group ID and older ones the Laue code.
LAUE = {**dict.fromkeys(range(100, 102), 1), **dict.fromkeys(range(102, 105), 2),
        **dict.fromkeys(range(105, 108), 22), **dict.fromkeys(range(108, 111), 4),
        **dict.fromkeys(range(111, 115), 42), **dict.fromkeys(range(115, 117), 3),
        **dict.fromkeys(range(117, 120), 32), **dict.fromkeys(range(120, 123), 6),
        **dict.fromkeys(range(123, 127), 62), **dict.fromkeys(range(127, 129), 23),
        **dict.fromkeys(range(129, 132), 43)}
HOLOHEDRY = {1: 101, 2: 104, 22: 107, 4: 110, 42: 114, 3: 116, 32: 119, 6: 122,
             62: 126, 23: 128, 43: 131}
# Hall symbol OIM writes when the file stores none (older layout). Only verified
# entries; others omit the line, which ANG readers do not need.
DEFAULT_HALL = {131: '-p_4_2_3'}

NOTES = """\
# VERSION 7
# NOTES: Start
# Version 1: phi1, PHI, phi2, x, y, iq (x*=0.1 & y*=0.1)
# Version 2: phi1, PHI, phi2, x, y, iq, ci
# Version 3: phi1, PHI, phi2, x, y, iq, ci, phase
# Version 4: phi1, PHI, phi2, x, y, iq, ci, phase, sem
# Version 5: phi1, PHI, phi2, x, y, iq, ci, phase, sem, fit
# Version 6: phi1, PHI, phi2, x, y, iq, ci, phase, sem, fit, PRIAS Bottom Strip, PRIAS Center Square, PRIAS Top Strip, Custom Value
# Version 7: phi1, PHI, phi2, x, y, iq, ci, phase, sem, fit. PRIAS, Custom, EDS and CMV values included if valid
# Phase index: 0 for single phase, starting at 1 for multiphase, -1 for non-indexed
# CMV = Correlative Microscopy value
# EDS = cumulative counts over a specific range of energies
# SEM = any external detector signal but usually the secondary electron detector signal
# NOTES: End"""


def _i(b, o):
	return struct.unpack_from('<i', b, o)[0]


def _f(b, o):
	return struct.unpack_from('<f', b, o)[0]


def _ints(b, o, n):
	return list(struct.unpack_from('<%di' % n, b, o))


def _floats(b, o, n):
	return list(struct.unpack_from('<%df' % n, b, o))


def _text(b, o, n):
	return b[o:o + n].split(b'\0', 1)[0].decode('latin-1').strip()


def _close(a, b, rtol=1e-5, atol=1e-8):
	"""numpy.isclose for scalars"""
	return abs(a - b) <= atol + rtol * abs(b)


def _phase(b, o, limit):
	"""Read one phase record starting at its 256-byte name; return it and its end."""
	def check(at):
		if at > limit:
			raise ValueError(f'Phase record at byte {o} runs past the phase section')
		return at
	nfam = _i(b, o + 284)
	if not 0 <= nfam <= 10000:
		raise ValueError(f'Implausible hkl family count {nfam} at byte {o + 284}')
	hkl_at = o + 288
	formula_at = hkl_at + 12 * nfam
	use_at = formula_at + 256 + 1024          # formula[256], info[1024]
	intensity_at = use_at + 4 * nfam
	structure = intensity_at + 4 * nfam
	layout, atoms = _i(b, check(structure + 172) - 12), _i(b, structure + 168)
	if not 0 <= atoms <= 1000:
		raise ValueError(f'Implausible atom count {atoms} at byte {structure + 168}')
	show_at = structure + 184 + 44 * atoms    # atoms are 44-byte records
	end = check(show_at + 4 * nfam + 148)
	hall = None
	if layout >= 3:                           # newer files: two arrays, then Hall symbol
		at = end + 4                          # count-prefixed int and float arrays
		for _ in range(2):
			at += 4 + 4 * _i(b, check(at + 4) - 4)
		length = _i(b, check(at + 8) - 4)     # an int, then the symbol's length
		hall = _text(b, at + 8, length)
		end = check(at + 8 + length)
	stored = _i(b, o + 256)
	group = stored if stored in LAUE else HOLOHEDRY.get(stored)
	hkl = _ints(b, hkl_at, 3 * nfam)
	return dict(
		layout=layout, name=_text(b, o, 256), symmetry=LAUE.get(stored, stored), point_group=group,
		hall=hall or DEFAULT_HALL.get(group),
		lattice=struct.unpack_from('<6f', b, o + 260),
		hkl=[tuple(hkl[3 * k:3 * k + 3]) for k in range(nfam)],
		formula=_text(b, formula_at, 256), info=_text(b, formula_at + 256, 1024),
		use=_ints(b, use_at, nfam), intensity=_floats(b, intensity_at, nfam),
		show=_ints(b, show_at, nfam)), end


def _layout(b):
	"""Common part of reading: header fields, phases and where the point data is."""
	phase_mark = b.find(MARKER)
	data_mark = _i(b, phase_mark + 8) if phase_mark >= 0 and phase_mark + 12 <= len(b) else -1
	if phase_mark < 0 or not phase_mark < data_mark < len(b) or b[data_mark:data_mark + 4] != MARKER:
		raise ValueError('not a recognised OSC file')
	nphases = _i(b, phase_mark + 20)
	if not 1 <= nphases <= 64:
		raise ValueError(f'Implausible phase count {nphases}')
	phases, o = [], phase_mark + 24
	for _ in range(nphases):
		record, o = _phase(b, o, data_mark)
		phases.append(record)

	data_end = _i(b, data_mark + 8)
	xstep, ystep = _f(b, data_mark + 16), _f(b, data_mark + 20)
	start = data_mark + 24
	if not start < data_end <= len(b):
		data_end = len(b)
	# The header's point count is columns x rows, which overstates hex scans, so
	# take the row width that makes the second point sit one x step from the first.
	size = data_end - start
	for width in range(len(COLUMNS), 4, -1):
		count, rest = divmod(size, 4 * width)
		if rest or count < 2:
			continue
		x0, y0, x1 = (_f(b, start + 4 * i) for i in (3, 4, width + 3))
		if x0 == 0 and y0 == 0 and _close(x1, xstep, rtol=1e-4):
			break
	else:
		raise ValueError('Could not determine the OSC data row width')
	return phases, xstep, ystep, start, count, width


def read_osc(path):
	"""Return ``(header, rows)``: a metadata dict and a list of per-point value lists."""
	b = Path(path).read_bytes()
	phases, xstep, ystep, start, count, width = _layout(b)
	flat = array('f')
	flat.frombytes(b[start:start + 4 * count * width])
	if sys.byteorder != 'little':
		flat.byteswap()
	rows = [flat[k * width:(k + 1) * width].tolist() for k in range(count)]
	nphases, invalid, hexgrid = len(phases), 0, False
	# Phase numbers: files with the newer phase layout (Hall symbols stored) count from 0, so
	# they are shifted to the .ang's 1-based numbers. Files with the older layout may already
	# count from 1 (OIM 5/6): those are shifted only if a point is stored with phase 0.
	newer = any(p['layout'] >= 3 for p in phases)
	shift = nphases > 1 and (newer or any(r[7] == 0 for r in rows))
	for r in rows:
		if width >= 13:
			r[10], r[12] = r[12], r[10]       # OSC stores PRIAS top strip first
		if shift and r[7] >= 0:
			r[7] += 1
		if r[5] < 0:                          # IQ -1 flags a point without a pattern
			r[5] = r[6] = 0.0
			invalid += 1
		if not hexgrid and _close(r[3] % xstep, xstep / 2, atol=xstep / 10):
			hexgrid = True
	hexgrid = hexgrid and count > 1
	# OIM writes NCOLS/NROWS as the stored values plus one, also for hex scans.
	ncols, nrows = _i(b, 16) + 1, _i(b, 20) + 1
	ncols, nrows = _scan_size(rows, ncols, nrows, ystep, hexgrid)
	x_star, y_star, z_star, wd = struct.unpack_from('<4f', b, PATTERN_CENTER)
	header = dict(
		x_star=x_star, y_star=y_star, z_star=z_star, working_distance=wd,
		tilt=_f(b, SAMPLE_TILT), elevation=_f(b, CAMERA_ELEVATION),
		azimuth=_f(b, CAMERA_AZIMUTH), xstep=xstep, ystep=ystep,
		grid='HexGrid' if hexgrid else 'SqrGrid',
		ncols_odd=ncols, ncols_even=ncols - 1 if hexgrid else ncols, nrows=nrows,
		phases=phases, invalid_points=invalid)
	return header, rows


def _points(ncols, nrows, hexgrid):
	"""Scan points of a grid (hex: rows alternate ncols and ncols - 1 points)."""
	return (nrows + 1) // 2 * ncols + nrows // 2 * (ncols - 1) if hexgrid else ncols * nrows


def _scan_size(rows, ncols, nrows, ystep, hexgrid):
	"""Columns / rows of the scan: the header's values when they fit the number of points, else counted
	from the points (some OIM versions store other values at those header offsets)."""
	count = len(rows)
	if ncols > 1 and nrows > 0 and _points(ncols, nrows, hexgrid) == count:
		return ncols, nrows
	if not count:
		return ncols, nrows
	y0 = rows[0][4]
	first = sum(1 for r in rows[:100000] if _close(r[4], y0, rtol=1e-5, atol=ystep / 100))  # points in the first row
	if hexgrid:
		n = max(1, int(round(2 * count / float(2 * first - 1))))  # rows from the count
		for m in (n, n - 1, n + 1):
			if m > 0 and _points(first, m, True) == count:
				return first, m
		return first, n
	return first, max(1, count // max(1, first))


def ang_header(h, columns):
	lines = ['# HEADER: Start', '# TEM_PIXperUM          1.000000',
	         f"# x-star                {h['x_star']:.6f}",
	         f"# y-star                {h['y_star']:.6f}",
	         f"# z-star                {h['z_star']:.6f}",
	         f"# WorkingDistance       {h['working_distance']:.6f}",
	         f"# SampleTiltAngle       {h['tilt']:.6f}",
	         f"# CameraElevationAngle  {h['elevation']:.6f}",
	         f"# CameraAzimuthalAngle  {h['azimuth']:.6f}",
	         '#', '# CartesianAlignment \ta || x, c* || z', '#']
	for number in range(len(h['phases']), 0, -1):   # OIM lists the last phase first
		p = h['phases'][number - 1]
		lines += [f'# Phase {number}', f"# MaterialName  \t{p['name']}",
		          f"# Formula     \t{p['formula']}", f"# Info\t\t{p['info']}",
		          f"# Symmetry              {p['symmetry']}"]
		if p['point_group']:
			lines.append(f"# PointGroupID          {p['point_group']}")
		if p['hall']:
			lines.append(f"# SpaceGroupHall        {p['hall']}")
		a, b, c, al, be, ga = p['lattice']
		lines += [f'# LatticeConstants      {a:.3f} {b:.3f} {c:.3f} {al:7.3f} {be:7.3f} {ga:7.3f}',
		          f"# NumberFamilies        {len(p['hkl'])}"]
		lines += [f'# hklFamilies   \t{h_:2d} {k:2d} {l:2d} {u} {i:.6f} {s}'
		          for (h_, k, l), u, i, s in zip(p['hkl'], p['use'], p['intensity'], p['show'])]
	lines += [f"# GRID: {h['grid']}", f"# XSTEP: {h['xstep']:.6f}", f"# YSTEP: {h['ystep']:.6f}",
	          f"# NCOLS_ODD: {h['ncols_odd']}", f"# NCOLS_EVEN: {h['ncols_even']}",
	          f"# NROWS: {h['nrows']}", '#', '# OPERATOR: \t', '#', '# SAMPLEID: \t', '#',
	          '# SCANID: \t', '#', *NOTES.splitlines(), f'# COLUMN_COUNT: {columns}',
	          '# COLUMN_HEADERS: ' + ', '.join(COLUMNS[:columns]),
	          '# COLUMN_UNITS: ' + ', '.join(UNITS[:columns]), '# COLUMN_NOTES: Start']
	for n in range(columns):
		unit = f' [{UNITS[n]}]' if UNITS[n] else ''
		lines.append(f'# Column {n + 1}: {COLUMNS[n]}{unit}')
	lines += ['# COLUMN_NOTES: End', '# HEADER: End']
	return lines


def write_ang(header, rows, path):
	columns = len(rows[0]) if rows else 10
	while columns > 10 and not any(r[columns - 1] for r in rows):
		columns -= 1   # OIM omits trailing optional columns that hold no values
	if 10 < columns < 13:
		columns = 13   # PRIAS columns come as a set of three
	# OIM rounds exact decimal ties away from zero; C printf rounds them to even.
	# Float32 values never lie within 2**-50 (relative) of a tie they do not hit,
	# so this nudge changes only the ties.
	nudge = 1 + 2.0 ** -50
	fmt = ' '.join(FORMATS[:columns])
	with open(path, 'w', newline='') as out:
		out.write('\r\n'.join(ang_header(header, columns)) + '\r\n')
		chunk = []
		for r in rows:
			chunk.append(fmt % tuple(v * nudge for v in r[:columns]))
			if len(chunk) == 65536:
				out.write('\r\n'.join(chunk) + '\r\n')
				chunk = []
		if chunk:
			out.write('\r\n'.join(chunk) + '\r\n')


def convert(osc, ang):
	"""Convert osc -> ang (written through a temporary file); return the header."""
	header, rows = read_osc(osc)
	tmp = Path(str(ang) + '.partial')
	try:
		write_ang(header, rows, tmp)
		tmp.replace(ang)
	finally:
		if tmp.exists():
			tmp.unlink()
	return header


def main(argv=None):
	parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
	parser.add_argument('osc', type=Path)
	parser.add_argument('ang', type=Path, nargs='?')
	parser.add_argument('--overwrite', action='store_true')
	args = parser.parse_args(argv)
	target = args.ang or args.osc.with_suffix('.ang')
	if target.exists() and not args.overwrite:
		sys.exit(f'{target} exists; pass --overwrite to replace it')
	header = convert(args.osc, target)
	names = ', '.join(p['name'] for p in header['phases'])
	print(f"{target}: {header['grid']} {header['ncols_odd']}x{header['nrows']}, "
	      f"step {header['xstep']:g} µm, phases: {names}")
	if header['invalid_points']:
		print(f"{header['invalid_points']} point(s) flagged without a pattern were written with "
		      'IQ 0 and CI 0; their Euler angles are as stored and may differ from OIM\'s export.')


if __name__ == '__main__':
	main()
