#!/usr/bin/env bash
# Regression tests for the EMSphInx GPU port.
#
# usage: hpc/regress.sh [options] [build_dir] [-- real_scan.nml ...]
#   build_dir           : CMake build directory (default: ./build-cuda)
#   --baseline=EXE      : IndexEBSD from another build (e.g. the original CPU code) to compare the CPU results against
#   --quick             : smaller synthetic scan and fewer GPU kernel tests
#   --keep              : keep the work directory
#   real_scan.nml ...   : your own namelists: each is indexed on CPU and GPU and the two maps are compared
#                         (outputs go to the work directory, your files are not touched; use roimask to keep it short)
#
# What is checked:
#   1. TestGpuMath, TestGpuBatch          (CPU only: GPU math and batching logic vs the original code)
#   2. TestGpuXCorr at several bandwidths (GPU vs CPU correlation + refinement), in double and in
#      mixed precision (--gpu-float: single precision cross correlation grid)
#   3. a synthetic EDAX scan (.up1 + .ang) simulated from the bundled Ni master pattern, indexed with
#      normalized / unnormalized correlation, with / without refinement:
#        CPU vs known orientations, GPU vs CPU, GPU --gpu-float vs GPU, CPU vs --baseline
#      and a very noisy synthetic scan indexed without averaging, with NPAR and with NLPAR
#      (averaging must reduce misindexed points, NLPAR at least as much as NPAR)
#   4. optional real scans: GPU vs CPU, GPU --gpu-float vs GPU
# Exit code: 0 all passed, 1 something failed. A summary table is printed at the end.
set -uo pipefail

SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD=""
BASE=""
QUICK=0
KEEP=0
REAL=()
while [[ $# -gt 0 ]]; do
	case "$1" in
		--baseline=*) BASE="${1#*=}";;
		--quick) QUICK=1;;
		--keep) KEEP=1;;
		--) shift; REAL=("$@"); break;;
		-h|--help) sed -n 2,22p "${BASH_SOURCE[0]}"; exit 0;;
		*) BUILD="$1";;
	esac
	shift
done
BUILD="$(cd "${BUILD:-$PWD/build-cuda}" && pwd)" || { echo "build directory not found"; exit 1; }
EXE="$BUILD/IndexEBSD"
T="$BUILD/test"
for f in "$EXE" "$T/MakeTestScan" "$T/CompareMaps"; do
	[[ -x "$f" ]] || { echo "missing $f (build the IndexEBSD MakeTestScan CompareMaps targets)"; exit 1; }
done
THREADS="${SLURM_CPUS_PER_TASK:-$(nproc)}"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/emsphinx-regress.XXXXXX")"
LOG="$WORK/regress.log"
[[ $KEEP -eq 1 ]] || trap 'rm -rf "$WORK"' EXIT

RESULTS=()
FAIL=0
record() {  # name status detail
	RESULTS+=("$(printf '%-44s %-5s %s' "$1" "$2" "$3")")
	[[ "$2" == "FAIL" ]] && FAIL=1
	printf '%-44s %-5s %s\n' "$1" "$2" "$3"
}
run_test() {  # name command...
	local name="$1"; shift
	"$@" >> "$LOG" 2>&1
	local rc=$?
	case $rc in
		0)  record "$name" PASS "";;
		77) record "$name" SKIP "no GPU";;
		*)  record "$name" FAIL "exit $rc, see log";;
	esac
}
compare() {  # name a b tol frac [flags]
	local name="$1" a="$2" b="$3"; shift 3
	local out; out="$("$T/CompareMaps" "$a" "$b" "$@" 2>&1)"
	local rc=$?
	echo "== $name"$'\n'"$out" >> "$LOG"
	local detail; detail="$(grep -m1 "^disorientation" <<< "$out" | sed 's/disorientation  : //')"
	[[ $rc -eq 0 ]] && record "$name" PASS "$detail" || record "$name" FAIL "${detail:-$(tail -1 <<< "$out")}"
}
setkey() {  # nml key value : replace a quoted string value
	sed -i "s#^\(\s*$2\s*=\s*\)'[^']*'#\1'$3'#I" "$1"
}
setflag() {  # nml key .TRUE./.FALSE.
	sed -i "s#^\(\s*$2\s*=\s*\)[^,/ ]*#\1$3#I" "$1"
}
index() {  # nml mode(cpu/gpu) tag
	local nml="$1" mode="$2" tag="$3"
	local dir; dir="$(dirname "$nml")"
	local tmp="$dir/$tag.nml"
	cp "$nml" "$tmp"
	setkey "$tmp" opath "$dir/"
	setkey "$tmp" datafile "$tag.h5"
	setkey "$tmp" vendorfile "$tag.ang"
	setkey "$tmp" ipfmap "$tag-ipf.png"
	setkey "$tmp" qualmap "$tag-qual.png"
	sed -i "s#^\(\s*nthread\s*=\s*\)[^,/ ]*#\1$THREADS#I" "$tmp"
	local cmd=("$EXE" "--$mode" "$tmp")
	[[ "$mode" == "gpu-float" ]] && cmd=("$EXE" --gpu --gpu-float "$tmp")
	[[ "$mode" == "base" ]] && cmd=("$BASE" "$tmp") # the original program has no backend options
	echo "== ${cmd[*]}" >> "$LOG"
	rm -f "$dir/$tag.ang"
	( cd "$dir" && "${cmd[@]}" ) >> "$LOG" 2>&1
	[[ -f "$dir/$tag.ang" ]]
}

echo "EMSphInx regression tests"
echo "build : $BUILD"
echo "work  : $WORK"
echo "log   : $LOG"
command -v nvidia-smi > /dev/null && nvidia-smi -L 2> /dev/null | head -4
GPU=0
# (capture first: with pipefail, grep -q closing the pipe early would make the check fail)
USAGE="$("$EXE" 2>&1)"  # no arguments prints the usage, including whether CUDA is compiled in
if [[ "$USAGE" == *"GPU support compiled: yes"* ]] && nvidia-smi -L > /dev/null 2>&1; then GPU=1; fi
echo "GPU indexing checks: $([[ $GPU -eq 1 ]] && echo enabled || echo "disabled (no CUDA build or no visible GPU)")"
echo

# 1/2. unit level checks
run_test "TestGpuMath (GPU math on CPU)" "$T/TestGpuMath"
run_test "TestGpuBatch (batch driver on CPU)" "$T/TestGpuBatch"
if [[ -x "$T/TestGpuXCorr" ]]; then
	if [[ $QUICK -eq 1 ]]; then SIZES="53:64"; else SIZES="53:256 68:128 88:64 128:16"; fi
	for s in $SIZES; do run_test "TestGpuXCorr bw=${s%%:*} n=${s##*:}" "$T/TestGpuXCorr" "${s%%:*}" "${s##*:}"; done
	if [[ $QUICK -eq 1 ]]; then SIZES="53:64"; else SIZES="53:256 88:64 150:8"; fi
	for s in $SIZES; do run_test "TestGpuXCorr --gpu-float bw=${s%%:*} n=${s##*:}" "$T/TestGpuXCorr" "${s%%:*}" "${s##*:}" 0 float; done
else
	record "TestGpuXCorr" SKIP "not built (CPU only build)"
fi

# 3. synthetic scan
SYN="$WORK/synthetic"
mkdir -p "$SYN"
if [[ $QUICK -eq 1 ]]; then DIMS="10 8"; else DIMS="24 16"; fi
if "$T/MakeTestScan" "$SRC/data/Ni {20kV 75.7deg}.sht" "$SYN" $DIMS 0.05 7 >> "$LOG" 2>&1; then
	for normed in .TRUE. .FALSE.; do
		for refine in .TRUE. .FALSE.; do
			cfg="normed=${normed//./} refine=${refine//./}"
			tag="n${normed:1:1}r${refine:1:1}"
			nml="$SYN/$tag-in.nml"
			cp "$SYN/scan.nml" "$nml"
			setflag "$nml" normed "$normed"
			setflag "$nml" refine "$refine"
			if index "$nml" cpu "$tag-cpu"; then
				compare "synthetic $cfg: CPU vs truth" "$SYN/$tag-cpu.ang" "$SYN/truth.ang" 2 0.05 --no-metric
			else
				record "synthetic $cfg: CPU" FAIL "IndexEBSD --cpu failed"
			fi
			if [[ $GPU -eq 1 ]]; then
				if index "$nml" gpu "$tag-gpu"; then
					compare "synthetic $cfg: GPU vs CPU" "$SYN/$tag-gpu.ang" "$SYN/$tag-cpu.ang" 0.01 0.005 --metric-tol=1e-3
					# mixed precision: single precision cross correlation grid, double precision refinement
					if index "$nml" gpu-float "$tag-gpuf"; then
						compare "synthetic $cfg: GPU --gpu-float vs GPU" "$SYN/$tag-gpuf.ang" "$SYN/$tag-gpu.ang" 0.1 0.005 --metric-tol=1e-3
					else
						record "synthetic $cfg: GPU --gpu-float" FAIL "IndexEBSD --gpu --gpu-float failed"
					fi
				else
					record "synthetic $cfg: GPU" FAIL "IndexEBSD --gpu failed"
				fi
			else
				record "synthetic $cfg: GPU vs CPU" SKIP "no GPU"
			fi
			if [[ -n "$BASE" ]]; then
				if index "$nml" base "$tag-base"; then
					compare "synthetic $cfg: CPU vs baseline" "$SYN/$tag-cpu.ang" "$SYN/$tag-base.ang" 0.001 0 --metric-tol=1e-4
				else
					record "synthetic $cfg: baseline" FAIL "baseline IndexEBSD failed"
				fi
			fi
		done
	done
else
	record "synthetic scan generation" FAIL "MakeTestScan failed"
fi

# 3b. neighbor pattern averaging on a noisy synthetic scan: must reduce misindexing vs no averaging
NOI="$WORK/noisy"
mkdir -p "$NOI"
if [[ $QUICK -eq 1 ]]; then NDIMS="16 12"; else NDIMS="30 20"; fi
if "$T/MakeTestScan" "$SRC/data/Ni {20kV 75.7deg}.sht" "$NOI" $NDIMS 0.35 5 >> "$LOG" 2>&1; then
	declare -A BADPCT
	for m in raw npar nlpar; do
		nml="$NOI/$m-in.nml"
		cp "$NOI/scan.nml" "$nml"
		[[ $m == npar  ]] && sed -i "s#^\(\s*bw\s*=\)# npar = 1,\n\1#I" "$nml"
		[[ $m == nlpar ]] && sed -i "s#^\(\s*bw\s*=\)# nlpar = 3,\n\1#I" "$nml"
		if index "$nml" cpu "$m-cpu"; then
			out="$("$T/CompareMaps" "$NOI/$m-cpu.ang" "$NOI/truth.ang" 3 1 --no-metric 2>&1)"
			echo "== noisy $m vs truth"$'\n'"$out" >> "$LOG"
			BADPCT[$m]="$(grep -m1 "^above" <<< "$out" | sed 's/.*(\([0-9.e+-]*\)%.*/\1/')"
		else
			record "noisy scan $m: CPU" FAIL "IndexEBSD --cpu failed"
		fi
	done
	if [[ -n "${BADPCT[raw]:-}" && -n "${BADPCT[npar]:-}" && -n "${BADPCT[nlpar]:-}" ]]; then
		detail="points >3 deg off: raw ${BADPCT[raw]}%, npar ${BADPCT[npar]}%, nlpar ${BADPCT[nlpar]}%"
		if awk -v r="${BADPCT[raw]}" -v a="${BADPCT[npar]}" -v b="${BADPCT[nlpar]}" 'BEGIN{exit !(a < r && b < r && b <= a)}'; then
			record "noisy scan: NPAR / NLPAR improve indexing" PASS "$detail"
		else
			record "noisy scan: NPAR / NLPAR improve indexing" FAIL "$detail"
		fi
	fi
	if [[ $GPU -eq 1 ]]; then
		if index "$NOI/nlpar-in.nml" gpu nlpar-gpu; then
			compare "noisy scan nlpar: GPU vs CPU" "$NOI/nlpar-gpu.ang" "$NOI/nlpar-cpu.ang" 0.01 0.005 --metric-tol=1e-3
		else
			record "noisy scan nlpar: GPU" FAIL "IndexEBSD --gpu failed"
		fi
	fi
else
	record "noisy scan generation" FAIL "MakeTestScan failed"
fi

# 4. real scans
i=0
for r in "${REAL[@]}"; do
	i=$((i + 1))
	[[ -f "$r" ]] || { record "real scan $r" FAIL "namelist not found"; continue; }
	dir="$WORK/real$i"
	mkdir -p "$dir"
	cp "$r" "$dir/in.nml"
	# keep relative input paths working: make ipath absolute
	ip="$(grep -i -m1 "^\s*ipath\s*=" "$r" | sed "s/.*'\(.*\)'.*/\1/")"
	rd="$(cd "$(dirname "$r")" && pwd)"
	[[ -z "$ip" ]] && ip="$rd/"
	[[ "$ip" != /* ]] && ip="$rd/$ip"
	grep -qi "^\s*ipath\s*=" "$dir/in.nml" && setkey "$dir/in.nml" ipath "$ip" || sed -i "s#^\s*&EMSphInx# \&EMSphInx\n ipath = '$ip',#I" "$dir/in.nml"
	grep -qi "^\s*opath\s*=" "$dir/in.nml" || sed -i "s#^\s*&EMSphInx# \&EMSphInx\n opath = '$dir/',#I" "$dir/in.nml"
	grep -qi "^\s*vendorfile\s*=" "$dir/in.nml" || sed -i "s#^\s*&EMSphInx# \&EMSphInx\n vendorfile = 'x.ang',#I" "$dir/in.nml"
	name="real $(basename "$r")"
	index "$dir/in.nml" cpu cpu || { record "$name: CPU" FAIL "IndexEBSD --cpu failed"; continue; }
	if [[ $GPU -eq 1 ]]; then
		if index "$dir/in.nml" gpu gpu; then
			compare "$name: GPU vs CPU" "$dir/gpu.ang" "$dir/cpu.ang" 0.01 0.005 --metric-tol=1e-3
			if index "$dir/in.nml" gpu-float gpuf; then
				compare "$name: GPU --gpu-float vs GPU" "$dir/gpuf.ang" "$dir/gpu.ang" 0.1 0.005 --metric-tol=1e-3
			else
				record "$name: GPU --gpu-float" FAIL "IndexEBSD --gpu --gpu-float failed"
			fi
		else
			record "$name: GPU" FAIL "IndexEBSD --gpu failed"
		fi
	else
		record "$name: GPU vs CPU" SKIP "no GPU"
	fi
	if [[ -n "$BASE" ]]; then
		if index "$dir/in.nml" base base; then
			compare "$name: CPU vs baseline" "$dir/cpu.ang" "$dir/base.ang" 0.001 0 --metric-tol=1e-4
		else
			record "$name: baseline" FAIL "baseline IndexEBSD failed"
		fi
	fi
done

echo
echo "================================ summary ================================"
printf '%s\n' "${RESULTS[@]}"
echo "========================================================================="
if [[ $FAIL -eq 0 ]]; then echo "ALL PASSED"; else echo "FAILURES - details in $LOG"; [[ $KEEP -eq 1 ]] || { cp "$LOG" "$PWD/regress-$(date +%Y%m%d-%H%M%S).log" && echo "log copied to $PWD"; }; fi
exit $FAIL
