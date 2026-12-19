#!/bin/bash
# Performance test of GPU indexing on a Kamiak camas H100 node, on one of your own scans.
#
#   sbatch ~/EMSphInx/hpc/perftest.slurm ~/emsphinx-scans/myscan/myscan.nml
#
# The namelist is any one the app wrote (each job folder has one) or your own. Your files are not changed:
# a copy is indexed in a work folder. Every combination of the settings below is indexed on a section of
# the scan, and a table of patterns per second and of where the time went is printed at the end of the
# job's output file (emsphinx-perf-<jobid>.out) and saved as a .csv next to it.
#
# Settings (environment variables, e.g.  sbatch --export=ALL,BWS="128 158" ~/EMSphInx/hpc/perftest.slurm scan.nml):
#   BWS       bandwidths to test                       (default "128 158")
#   MODES     double and/or float (fast mode)          (default "double float")
#   THREADS   CPU threads to test                      (default "20 40"; at most --cpus-per-task)
#   STREAMS   GPU work queues per GPU (--gpu-streams)  (default "2")
#   PATTERNS  about how many patterns each run indexes (default 20000; the first rows of the scan)
#   AVERAGE   1 to keep the namelist's NPAR / NLPAR averaging (default 0: off, it runs before indexing
#             and would be timed separately anyway)
#   PROFILE   1 to also run the first combination (first of BWS, MODES, THREADS, STREAMS) under NVIDIA Nsight
#             Systems (nsys, part of the CUDA toolkit) and print the GPU time of each step of the pipeline
#             (FFT, GEMM, peak search, ...); "only" to run just that profile and skip the table, e.g.
#             sbatch --export=ALL,PROFILE=only,BWS=127,MODES=float,THREADS=20,PATTERNS=5000 perftest.slurm scan.nml
#
# The table says, for every run, whether it was limited by the CPU threads preparing patterns
# (image processing, back projection, spherical harmonic transform) or by the GPU.
#SBATCH --job-name=emsphinx-perf
#SBATCH --partition=camas
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=40
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=emsphinx-perf-%j.out
set -uo pipefail

NML_IN="${1:?usage: sbatch perftest.slurm scan.nml}"
NML_IN="$(cd "$(dirname "$NML_IN")" && pwd)/$(basename "$NML_IN")"
[[ -f "$NML_IN" ]] || { echo "namelist not found: $NML_IN"; exit 1; }

SRC="${EMSPHINX_SRC:-$HOME/EMSphInx}"
BUILD="${EMSPHINX_BUILD:-$SRC/build-cuda}"
EXE="${EMSPHINX_EXE:-$BUILD/IndexEBSD}"
BWS="${BWS:-128 158}"
MODES="${MODES:-double float}"
THREADS="${THREADS:-20 40}"
STREAMS="${STREAMS:-2}"
PATTERNS="${PATTERNS:-20000}"
AVERAGE="${AVERAGE:-0}"
PROFILE="${PROFILE:-0}"
NCPU="${SLURM_CPUS_PER_TASK:-$(nproc)}"

# modules: the same ones the build used; EMSPHINX_MODULES=none skips this
if [[ "${EMSPHINX_MODULES:-}" != none ]]; then
	source "$SRC/hpc/modules.sh"
	emsphinx_load_modules "${EMSPHINX_MODULES:-gcc/11.5 cuda/12.2.0 hdf5/1.10.2}" || exit 1
fi
export OMP_NUM_THREADS=1
[[ -x "$EXE" ]] || { echo "IndexEBSD not found: $EXE"; exit 1; }

WORK="$(dirname "$NML_IN")/perftest-${SLURM_JOB_ID:-$$}"
mkdir -p "$WORK"
CSV="$WORK/perftest.csv"
LOG="$WORK/runs.log"
: > "$LOG"

# namelist helpers: read a value, replace a quoted string, replace a number list
getval() { sed -n "s#^\s*$2\s*=\s*\(.*\)#\1#Ip" "$1" | head -1 | sed "s#,\s*\$##; s#^'##; s#'\$##"; }
setstr() { sed -i "s#^\(\s*$2\s*=\s*\)'[^']*'#\1'$3'#I" "$1"; }
setnum() { sed -i "s#^\(\s*$2\s*=\s*\)[^/]*#\1$3,#I" "$1"; }

# scan width: from scandims (numbers, or the .ang it names) -> section of the first rows
IPATH="$(getval "$NML_IN" ipath)"
SD="$(getval "$NML_IN" scandims)"
if [[ "$SD" =~ ^[[:space:]]*([0-9]+)[[:space:]]*,[[:space:]]*([0-9]+) ]]; then
	COLS="${BASH_REMATCH[1]}"; ROWS="${BASH_REMATCH[2]}"
else
	ANG="$SD"; [[ "$ANG" != /* ]] && ANG="$IPATH$ANG"
	COLS="$(grep -m1 -i "NCOLS_ODD" "$ANG" | awk '{print $NF}')"
	EVEN="$(grep -m1 -i "NCOLS_EVEN" "$ANG" | awk '{print $NF}')"
	ROWS="$(grep -m1 -i "NROWS" "$ANG" | awk '{print $NF}')"
	[[ -n "$EVEN" && "$EVEN" -lt "$COLS" ]] && COLS="$EVEN"  # hex grid: rows of the shorter length
fi
[[ -n "${COLS:-}" && -n "${ROWS:-}" ]] || { echo "couldn't read the scan size from scandims = $SD"; exit 1; }
NR=$(( (PATTERNS + COLS - 1) / COLS )); (( NR > ROWS )) && NR=$ROWS
ROI="0, 0, $COLS, $NR"
NPAT=$(( COLS * NR ))

echo "EMSphInx GPU performance test"
echo "  namelist  : $NML_IN"
echo "  program   : $EXE"
echo "  node      : $(hostname), $NCPU CPU cores allocated ($(grep -m1 'model name' /proc/cpuinfo | sed 's/.*: //'))"
echo "  GPU       : $(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null | head -1)"
echo "  patterns  : $(getval "$NML_IN" patfile) ($(getval "$NML_IN" patdims | tr -d ' ') px), scan $COLS x $ROWS, testing the first $NR rows = $NPAT patterns"
echo "  settings  : bw [$BWS], precision [$MODES], threads [$THREADS], GPU streams [$STREAMS], averaging $([[ $AVERAGE == 1 ]] && echo 'as in the namelist' || echo off)"
echo "  work dir  : $WORK"
echo

echo "bw,precision,threads,streams,patterns,seconds,pat_per_s,cpu_prepare_pct,wait_gpu_pct,gpu_correlate_pct,gpu_refine_pct,gpu_busy_pct,cpu_busy_pct,limit" > "$CSV"
ROWS_OUT=()
run() {  # bw mode threads streams [warmup]
	local bw=$1 mode=$2 th=$3 st=$4 tag="bw$1-$2-t$3-s$4"
	(( th > NCPU )) && { echo "skipping $tag: only $NCPU cores allocated"; return; }
	local nml="$WORK/$tag.nml"
	cp "$NML_IN" "$nml"
	setstr "$nml" opath "$WORK/"
	setstr "$nml" datafile "$tag.h5"
	setstr "$nml" vendorfile "$tag.ang"
	setstr "$nml" ipfmap "$tag-ipf.png"
	setstr "$nml" qualmap "$tag-qual.png"
	setstr "$nml" roimask "$ROI"
	setnum "$nml" bw "$bw"
	setnum "$nml" nthread "$th"
	if [[ $AVERAGE != 1 ]]; then setnum "$nml" npar 0; setnum "$nml" nlpar 0; fi
	local args=(--gpu --threads="$th" --gpu-streams="$st")
	[[ $mode == float ]] && args+=(--gpu-float)
	local out="$WORK/$tag.log" wrap=()
	[[ ${5:-} == profile ]] && { out="$WORK/$tag-profile.log"; wrap=("$NSYS" profile --trace=cuda --sample=none --cpuctxsw=none --force-overwrite=true -o "$WORK/$tag-profile"); }
	echo "== $tag: ${wrap[*]} $EXE ${args[*]} $nml" >> "$LOG"
	( cd "$WORK" && "${wrap[@]}" "$EXE" "${args[@]}" "$nml" ) > "$out" 2>&1
	local rc=$?
	cat "$out" >> "$LOG"
	[[ ${5:-} == warmup ]] && return
	if [[ ${5:-} == profile ]]; then profile_report "$tag" "$out" $rc; return; fi
	if [[ $rc -ne 0 ]] || ! grep -q "pat/s)" "$out"; then
		local why; why="$(grep -v '^\s*$' "$out" | tail -1 | cut -c1-90)"
		ROWS_OUT+=("$(printf '%4s %-7s %4s %3s  %-60s' "$bw" "$mode" "$th" "$st" "FAILED: ${why:-exit $rc, see $out}")")
		echo "$bw,$mode,$th,$st,$NPAT,,,,,,,,,failed" >> "$CSV"
		return
	fi
	local secs rate
	secs="$(grep -m1 "s to index (" "$out" | awk '{print $1}' | tr -d s)"
	rate="$(grep -m1 "s to index (" "$out" | sed 's/.*(\([0-9.]*\) pat\/s).*/\1/')"
	pct() { grep -m1 "$1" "$out" | awk '{for(i=1;i<=NF;i++) if($i ~ /%$/) {print $i; exit}}' | tr -d %; }
	local prep wait corr refn gbusy cbusy lim
	prep="$(pct "CPU: process")"; wait="$(pct "waiting for a free")"; corr="$(pct "GPU: cross")"; refn="$(pct "GPU: refinement")"
	gbusy="$(grep -m1 "GPU engines busy" "$out" | sed 's/.*busy \([0-9]*\)%.*/\1/')"
	cbusy="$(grep -m1 "GPU engines busy" "$out" | sed 's/.*patterns \([0-9]*\)%.*/\1/')"
	lim="$(grep -m1 "=>" "$out" | sed 's/.*=> //; s/:.*//')"; lim="${lim:-?}"
	echo "$bw,$mode,$th,$st,$NPAT,$secs,$rate,$prep,$wait,$corr,$refn,$gbusy,$cbusy,$lim" >> "$CSV"
	ROWS_OUT+=("$(printf '%4s %-7s %4s %3s %9.0f %8s%% %8s%% %8s%% %8s%% %6s%% %6s%%  %s' "$bw" "$mode" "$th" "$st" "$rate" "${prep:-?}" "${wait:-?}" "${corr:-?}" "${refn:-?}" "${gbusy:-?}" "${cbusy:-?}" "$lim")")
	echo "$tag: $rate pat/s ($lim)"
}

# Nsight Systems: on the PATH, or in the CUDA toolkit nvcc belongs to
find_nsys() {
	command -v nsys 2>/dev/null && return
	local root; root="$(dirname "$(dirname "$(command -v nvcc 2>/dev/null || echo /x/x/x)")")"
	ls -d "$root"/bin/nsys "$root"/nsight-systems-*/bin/nsys "${CUDA_HOME:-/x}"/bin/nsys "${CUDA_HOME:-/x}"/nsight-systems-*/bin/nsys \
		/opt/nvidia/nsight-systems/*/bin/nsys 2>/dev/null | sort -V | tail -1
}
profile_report() {  # tag log rc
	local tag=$1 out=$2 rc=$3 rep="$WORK/$1-profile.nsys-rep"
	[[ -f "$rep" ]] || rep="$WORK/$1-profile.qdrep"  # older nsys
	local speed last
	speed="$(grep -m1 's to index' "$out")"
	[[ $rc -eq 0 && -n "$speed" ]] || speed="FAILED, see $out"
	PROFILE_OUT+=("Profile of $tag, $NPAT patterns: $speed")
	if [[ ! -f "$rep" ]]; then
		last="$(grep -v '^[[:space:]]*$' "$out" | tail -1 | cut -c1-120)"
		PROFILE_OUT+=("  no profile written: $last")
		return
	fi
	local k="$WORK/$tag-kernels.csv" m="$WORK/$tag-memops.csv" r
	for r in cuda_gpu_kern_sum gpukernsum; do "$NSYS" stats --report $r --format csv --output - "$rep" > "$k" 2>/dev/null; grep -q "Total Time" "$k" && break; done
	for r in cuda_gpu_mem_time_sum gpumemtimesum; do "$NSYS" stats --report $r --format csv --output - "$rep" > "$m" 2>/dev/null; grep -q "Total Time" "$m" && break; done
	local nph summary
	nph="$(grep -i -m1 '^[[:space:]]*masterfile' "$NML_IN" | grep -o -i '[.]sht' | wc -l)"; (( nph < 1 )) && nph=1
	summary="$(python3 "$SRC/hpc/gpuprofile.py" "$k" "$m" $(( NPAT * nph )) "$NPAT" 2>&1)"
	PROFILE_OUT+=("$summary")
	PROFILE_OUT+=("  profile: $rep - open it in Nsight Systems for the timeline")
}
PROFILE_OUT=()
NSYS=""
if [[ $PROFILE != 0 ]]; then
	NSYS="$(find_nsys)"
	if [[ -n "$NSYS" ]]; then echo "profiling with $NSYS ($("$NSYS" --version 2>/dev/null | head -1))"
	else echo "PROFILE: nsys (NVIDIA Nsight Systems) not found in the loaded CUDA module, no profile"; PROFILE=0; fi
fi

# warm up (file cache, GPU start up), not counted
set -- $BWS; FIRSTBW=$1; set -- $THREADS; FIRSTTH=$1; set -- $MODES; FIRSTMODE=$1; set -- $STREAMS; FIRSTST=$1
run "$FIRSTBW" double "$FIRSTTH" 2 warmup

if [[ $PROFILE != only ]]; then
	for bw in $BWS; do for mode in $MODES; do for th in $THREADS; do for st in $STREAMS; do
		run "$bw" "$mode" "$th" "$st"
	done; done; done; done
fi
[[ $PROFILE != 0 ]] && run "$FIRSTBW" "$FIRSTMODE" "$FIRSTTH" "$FIRSTST" profile

if (( ${#PROFILE_OUT[@]} )); then
	echo
	for r in "${PROFILE_OUT[@]}"; do echo "$r"; done
fi
(( ${#ROWS_OUT[@]} )) || { echo; echo "full logs: $LOG"; exit 0; }
echo
echo "Results ($NPAT patterns each; percentages: share of the summed thread time)"
printf '%4s %-7s %4s %3s %9s %9s %9s %9s %9s %7s %7s  %s\n' bw mode thr str "pat/s" "CPU prep" "wait GPU" "GPU corr" "GPU refn" "GPU on" "CPU on" "limited by"
for r in "${ROWS_OUT[@]}"; do echo "$r"; done
echo
echo "How to read it:"
echo "  CPU prep = image processing + back projection + spherical harmonic transform on the CPU threads"
echo "  wait GPU = threads waiting for a free GPU work queue; GPU on / CPU on = how busy the GPU / the CPU threads were"
echo "  CPU bound: more threads help, and moving that preparation to the GPU would help."
echo "  GPU bound: more threads don't help; fast mode (float) and GPU-side changes do."
echo
echo "CSV: $CSV   full logs: $LOG"
