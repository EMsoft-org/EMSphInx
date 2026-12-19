#!/usr/bin/env python3
"""Summarize an Nsight Systems profile of IndexEBSD by step of the GPU pipeline.

    gpuprofile.py kernels.csv memops.csv correlations patterns

kernels.csv / memops.csv: output of  nsys stats --format csv --report cuda_gpu_kern_sum / cuda_gpu_mem_time_sum
correlations: patterns x phases indexed in the profiled run (for the time per correlation)
Used by perftest.slurm (PROFILE=1). Works with the python3 of the cluster (3.6+).
"""
import csv
import sys

# step of the pipeline for a kernel name (first match wins), in pipeline order
STEPS = [
	("build pattern tables (GN)", ("buildgnkernel",)),
	("GEMM (cuBLAS)", ("gemm", "xmma", "cutlass", "sm90_", "sm80_")),
	("scatter into spectrum", ("scatterkernel",)),
	("spread into FFT layout", ("spreadkernel",)),
	("FFT (cuFFT)", ("fft",)),
	("peak search", ("peakpartialkernel", "peakfinalkernel")),
	("refinement", ("evalkernel", "newtonkernel", "valuekernel")),
	("precision conversion", ("convertkernel",)),
	("reference tables (once)", ("buildfmkernel",)),
]


def read_rows(path, name_cols):
	"""rows of an nsys stats csv as (name, total ns, count); skips anything before the header line"""
	try:
		with open(path, newline="") as f:
			lines = f.read().splitlines()
	except OSError:
		return []
	start = next((i for i, l in enumerate(lines) if "Total Time" in l), None)
	if start is None:
		return []
	out = []
	for r in csv.DictReader(lines[start:]):
		name = next((r[c] for c in name_cols if c in r and r[c]), "")
		tot = next((r[c] for c in r if c and c.startswith("Total Time")), "")
		cnt = next((r[c] for c in ("Instances", "Count", "Calls") if c in r), "0")
		try:
			out.append((name, float(tot.replace(",", "")), int(float(cnt.replace(",", "") or 0))))
		except ValueError:
			pass
	return out


def step_of(name):
	low = name.lower()
	for step, keys in STEPS:
		if any(k in low for k in keys):
			return step
	return "other kernels"


def main():
	if len(sys.argv) < 5:
		print(__doc__)
		return 1
	kern = read_rows(sys.argv[1], ("Name",))
	mem = read_rows(sys.argv[2], ("Operation", "Name"))
	ncorr = max(1, int(sys.argv[3]))
	npat = max(1, int(sys.argv[4]))
	if not kern:
		print("no GPU kernels in the profile (was the GPU used? see the profiled run's log)")
		return 1

	steps = {}
	for name, ns, n in kern:
		s = steps.setdefault(step_of(name), [0.0, 0])
		s[0] += ns
		s[1] += n
	for name, ns, n in mem:
		low = name.lower()
		key = "memset (zeroing spectra)" if "memset" in low else "copies host <-> GPU" if ("htod" in low or "dtoh" in low or "host" in low) else "copies on the GPU"
		s = steps.setdefault(key, [0.0, 0])
		s[0] += ns
		s[1] += n
	total = sum(v[0] for v in steps.values())
	order = [s for s, _ in STEPS] + ["memset (zeroing spectra)", "copies on the GPU", "copies host <-> GPU", "other kernels"]
	corr_steps = {s for s, _ in STEPS[:6]} | {"memset (zeroing spectra)"}

	print("GPU time by step (summed over the GPU's work queues; %d patterns, %d correlations = patterns x phases)" % (npat, ncorr))
	print("  %-28s %10s %7s %12s %10s" % ("step", "total ms", "share", "us / corr.", "launches"))
	corr_total = 0.0
	for s in order:
		if s not in steps:
			continue
		ns, n = steps[s]
		per = ns / 1e3 / (ncorr if s in corr_steps else npat)
		if s in corr_steps:
			corr_total += ns
		print("  %-28s %10.1f %6.1f%% %12.1f %10d%s" % (s, ns / 1e6, 100 * ns / total, per, n, "" if s in corr_steps else "  (us per pattern)"))
	print("  %-28s %10.1f %6.1f%% %12.1f" % ("correlation total", corr_total / 1e6, 100 * corr_total / total, corr_total / 1e3 / ncorr))
	print()
	print("Top kernels:")
	for name, ns, n in sorted(kern, key=lambda r: -r[1])[:15]:
		short = name if len(name) <= 90 else name[:87] + "..."
		print("  %8.1f ms %6.1f%% %8d x  %s" % (ns / 1e6, 100 * ns / total, n, short))
	return 0


if __name__ == "__main__":
	sys.exit(main())
