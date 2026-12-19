# GPU indexing performance: history and current state

This page records how fast the GPU indexer is on a real scan and how it got there. Every number comes from a job log run on the WSU Kamiak `camas` partition. Numbers that were estimated rather than measured are marked as estimates. The raw numbers are also in [perf-history.csv](perf-history.csv), one row per run. A PDF copy is in [PERFORMANCE.pdf](PERFORMANCE.pdf).

**Current state (commit `b43ce3b`, 2026-12-19):**

| | |
|---|---|
| Throughput | **4,168.2 patterns/s** on 2 × H100 PCIe |
| Full scan (1,005,615 patterns) | **241.3 s** to index, 266 s including NPAR averaging |
| Speed-up over the first GPU run at bandwidth 127 | **3.56×** (from 1,171.5 patterns/s) |
| Compared with OIM on the same kind of scan (~750 patterns/s) | about **5.6×** |
| Limit | GPU bound: both GPUs busy 100% of the time |
| Accuracy | GPU regression ALL PASSED on this commit (section 4) |
| Search | full search at the full bandwidth; no coarse search, no shortcuts |

## 1. Test setup

All the full-scan runs below index the same scan with the same settings. Only the commit (and, for the first run, the bandwidth and thread count) changes.

| Setting | Value |
|---|---|
| Scan | S11, cobalt, 1053 × 955 hex grid, read as a square grid: **1,005,615 patterns** |
| Patterns | 120 × 120 px, 16 bit, EDAX `.up1` |
| Phases | 2: Co beta (m3m, 4-fold, mirror) and Co alpha (6/mmm, 6-fold, mirror), so **2 correlations per pattern** |
| Averaging | NPAR 7 × 7, done in memory before indexing (not counted in "to index") |
| Bandwidth | 127 (grid side 256); the first run used 158 (side 315) |
| Precision | fast mode: single-precision cross correlation, double-precision refinement (`--gpu-float`) |
| GPUs | 2 × NVIDIA H100 PCIe 80 GB (sm_90, 114 SMs), node `sn18`; the cluster allows 2 GPUs per user |
| GPU engines | 4 (2 per GPU), batch size 64 |
| CPU threads | 20 (the `0c7e004` and `b43ce3b` runs used 40; every run is GPU bound, so the thread count should change the speed little) |
| Software | CUDA 12.2.0, gcc 11.5 |

## 2. History

### Throughput over time

```mermaid
xychart-beta
    title "Full scan throughput (patterns/s, higher is better; OIM ~750 also shown as a line)"
    x-axis ["OIM (reported)", "0c7e004 (bw158)", "04eaaf3", "e8fbe2f", "6a1d5d4", "b43ce3b"]
    y-axis "patterns / s" 0 --> 4500
    bar [750, 658, 1171.5, 1249.0, 3739.7, 4168.2]
    line [750, 750, 750, 750, 750, 750]
```

```mermaid
xychart-beta
    title "Time to index the full scan (s, lower is better)"
    x-axis ["OIM (est.)", "04eaaf3", "e8fbe2f", "6a1d5d4", "b43ce3b"]
    y-axis "seconds" 0 --> 1400
    bar [1341, 858.4, 805.1, 268.9, 241.3]
```

### Full-scan runs

| Date | Commit | What changed | bw | Threads | Time to index | Patterns/s | Change | vs OIM ³ |
|---|---|---|---|---|---|---|---|---|
| 2026-12-18 | `0c7e004` | GPU port with fast mode | 158 | 40 | ~1,528 s (from patterns/s) | 658 ¹ | first measurement | 0.88× |
| 2026-12-18 | `04eaaf3` | same GPU code, bandwidth 127 | 127 | 20 | 858.4 s | 1,171.5 | baseline for the tuning below | 1.56× |
| 2026-12-18 | `e8fbe2f` | skip guaranteed zeros in the GEMMs (`691c998`) | 127 | 20 | 805.1 s | 1,249.0 | **+6.6%** | 1.67× |
| 2026-12-19 | `6a1d5d4` | 2D FFTs on contiguous data | 127 | 20 | 268.9 s | 3,739.7 | **+199% (2.99×)** | 4.99× |
| 2026-12-19 | `b43ce3b` | tiled spread kernel | 127 | 40 ² | 241.3 s | 4,168.2 | **+11.5%** | 5.56× |

¹ Reported by the user; the pasted log had no time line. The `0c7e004` run used bandwidth 158 and 40 threads, so it isn't directly comparable with the bandwidth-127 runs. A bandwidth-158 grid (315³) holds about 1.9× as many points as a bandwidth-127 grid (256³).

² 40 threads instead of 20. The run is GPU bound and the CPU threads were busy only 17% of the time, so the extra threads should account for little of the gain; a 20-thread run would confirm.

³ Against OIM's reported ~750 patterns/s; see the next section for what that number does and doesn't cover.

### Compared with OIM

EDAX OIM is the indexing software these scans are usually run with. OIM's run here was **spherical indexing on a GPU**, built on EMsoft code (as reported by the user), so it's the same family of algorithm as EMSphInx. That makes the speed comparison much more meaningful than a comparison with Hough indexing would be. The only OIM figure so far is **about 750 patterns/s**. The OIM version, its bandwidth and other settings, and its GPU aren't recorded yet, so treat the comparison as a guide, not a controlled benchmark.

| | OIM (reported) | EMSphInx GPU, `b43ce3b` |
|---|---|---|
| Method | spherical indexing on a GPU, EMsoft based | spherical indexing: full SO(3) cross correlation at bandwidth 127, then Newton refinement |
| Patterns/s | ~750 | 4,168.2 |
| This scan (1,005,615 patterns) | ~1,341 s, about 22 min (estimate: patterns ÷ 750) | 241.3 s to index, 266 s with NPAR averaging |
| Speed relative to OIM | 1× | about **5.6×** |
| Bandwidth | not recorded | 127 |
| GPU | not recorded | 2 × H100 PCIe 80 GB |
| CPU | not recorded | 20–40 cores (Kamiak `camas`) |
| Pattern averaging | not recorded | NPAR 7 × 7 |

When EMSphInx passed OIM:
- `0c7e004` at bandwidth 158 was a little slower than OIM (0.88×).
- From `04eaaf3` on, at bandwidth 127, every GPU run has been faster than OIM: 1.56× at first, now 5.56×.

**Hardware matters here.** Two data-center H100s are likely much faster hardware than a typical OIM workstation GPU. Part of the 5.6× may be hardware rather than software. A fair comparison needs the OIM GPU model, and ideally both programs on comparable hardware, or results reported per GPU and per unit of GPU memory bandwidth.

**The confidence index may not be comparable.** EMSphInx writes its cross-correlation value into the CI column of the `.ang` file. How OIM fills CI for spherical indexing isn't recorded here; if it isn't the same quantity, the two CI maps can't be compared number for number. Orientation maps can always be compared, for example by misorientation between the two maps point by point.

To make this a fair benchmark, record for the OIM run:
- the OIM version;
- the spherical indexing settings: bandwidth, refinement, pattern size or binning, and averaging;
- the computer: GPU model, CPU and cores;
- the time for this same S11 scan;
- what OIM writes into the CI column.

### How the time was spent in each run

The indexer prints this breakdown at the end of every job. The seconds are summed over all CPU threads. Each thread prepares a pattern on the CPU, waits for a free GPU engine, then waits for the GPU's results.

| | `0c7e004` bw158, 40 thr | `04eaaf3` | `e8fbe2f` | `6a1d5d4` | `b43ce3b`, 40 thr |
|---|---|---|---|---|---|
| CPU: process + back project + SHT | 3,263.4 s (5.3%) | 1,648.8 s (9.6%) | 1,677.8 s (10.4%) | 1,650.6 s (30.7%) | 1,661.5 s (17.2%) |
| waiting for a free GPU engine | 51,649.0 s (84.6%) | 12,073.0 s (70.4%) | 11,190.1 s (69.5%) | 2,646.1 s (49.2%) | 7,008.8 s (72.7%) |
| GPU: cross correlation + peaks | 5,916.8 s (9.7%) | 3,317.5 s (19.3%) | 3,103.8 s (19.3%) | 958.5 s (17.8%) | 847.9 s (8.8%) |
| GPU: refinement | 190.6 s (0.3%) | 114.3 s (0.7%) | 114.9 s (0.7%) | 115.7 s (2.2%) | 115.6 s (1.2%) |
| read patterns, peak interpolation, assemble | 4.0 s | 3.8 s | 6.9 s | 3.9 s | 4.5 s |
| GPU engines busy | 100% | 100% | 100% | 100% | 100% |
| CPU threads busy preparing patterns | 5% | 10% | 10% | 31% | 17% |

All five runs are GPU bound: the GPUs never wait for the CPU. The CPU's own work stayed the same (about 1,650 s at bandwidth 127, about 600 patterns/s per thread). With 20 threads, the time spent waiting on the GPU fell by 4.6× from `04eaaf3` to `6a1d5d4`. The `b43ce3b` run had 40 threads, so more of them sat waiting (7,008.8 s); its waiting time isn't comparable with the 20-thread runs.

### GPU throughput per device

Because every run is GPU bound, the overall rate shows how fast each GPU works through the correlations (2 per pattern). This is wall-clock time per correlation per GPU, with both of the GPU's engines overlapping:

| Commit | bw | Patterns/s per GPU | Wall time per correlation per GPU |
|---|---|---|---|
| `0c7e004` | 158 | 329 | ~1,520 µs |
| `04eaaf3` | 127 | 586 | 854 µs |
| `e8fbe2f` | 127 | 624 | 801 µs |
| `6a1d5d4` | 127 | 1,870 | 267 µs |
| `b43ce3b` | 127 | 2,084 | 240 µs |

### Changes, in order

**2026-12-07, `de90158`: GPU port.** The cross correlation moved to CUDA: the spectrum is filled with cuBLAS GEMMs, the 3D correlation grid comes from cuFFT, and the peak search and Newton refinement run on the GPU. Several GPUs and several engines per GPU are used through an engine pool. A first microbenchmark on one H100 (`TestGpuXCorr`, bandwidth 53, 256 patterns, one phase, double precision, first-call overhead included):

| | CPU, 1 thread | GPU |
|---|---|---|
| interpolated | 71.3 patterns/s | 4,769.8 patterns/s |
| refined | 50.2 patterns/s | 5,369.5 patterns/s |

**2026-12-09, `0847740`: regression suite.** `hpc/regress.sh` compares GPU against CPU on synthetic scans (fast mode against double precision was added to it later). It has to pass before a speed change counts (see section 4).

**2026-12-15, `38e53cf`: fast mode (`--gpu-float`).** The big correlation grid (GEMM, scatter, FFT, peak search) runs in single precision; the reference tables are built in double and rounded once, and refinement stays in double. The H100's FP64 tensor cores already make the double-precision GEMMs fast, so fast mode mainly speeds up the FFT and memory traffic. It's the mode used in all the runs above.

**2026-12-18, `0b92464` and `d95ac02`: measuring tools.** The job log now prints the time breakdown above, and `hpc/perftest.slurm` runs a scan at several bandwidths, precisions and thread counts.

**2026-12-18, `691c998`: skip guaranteed zeros (+6.6%).** The reference spectrum of a crystal with an n-fold axis is zero unless the order m is a multiple of n, and with an equatorial mirror half of what is left is also zero. The GEMMs now only multiply the non-zero part, in compact tables per parity group. The CPU code already skipped these. The results are identical, because the skipped values are exact zeros.

**2026-12-18, `82bd0b1`: GPU profiling.** `PROFILE=1` (or `only`) in `perftest.slurm` runs one setting under Nsight Systems and prints the GPU time per step (`hpc/gpuprofile.py`).

**2026-12-19, `6a1d5d4`: contiguous FFT layout (2.99×).** The profile below showed the 2D FFT taking 84% of GPU time. It was reading its data with a stride of 129 elements. The non-zero spectrum columns now go into a contiguous buffer, cuFFT transforms them there in one batched call per pattern, and a light kernel spreads them back into the full grid for the last 1D FFT. It's the same FFT on the same numbers, so only the rounding order changes.

**2026-12-19, `b43ce3b`: spread kernel rewrite (+11.5%).** The new profile showed the spread step that came with `6a1d5d4` taking 24.6% of GPU time. It was limited by integer division, not by memory. It's rewritten as a tiled kernel; see section 3. Measured: 4,168.2 patterns/s, against an estimate of about 4,300.

**2026-12-19, `6f3d157`: refinement table layout (not measured yet).** Refinement (`evalKernel`, double precision) was 90.5 µs per pattern in the `6a1d5d4` profile, about 13% of GPU time. Each GPU thread works on one (m, n) pair and steps through the degrees j. Each step reads 6 values from the Wigner recursion tables (`pW`, `pB`). Those were stored as [k][m][j], so the 32 threads of a warp read 32 scattered addresses, and the threads were at different j.
- The tables are now stored as [j][a][b]. The same values are mirrored over a and b, so neighbouring threads read neighbouring entries.
- Each warp now starts its j loop at its smallest starting degree, so all its threads are at the same j. A thread skips the degrees before its own start.
- Every thread does exactly the same arithmetic as before, so the results are bit-identical. `TestGpuMath` checks this: 0 differing values, for derivatives and plain values, with mirrors and 1- to 6-fold symmetry, and with warps of 32, 7 and 1 pairs.
- Expected gain: the table reads drop from about 7 scattered memory transactions per step to about 1 (the pattern's spectrum is still read with a stride). How much of the 90.5 µs that saves isn't known yet (estimate: a few percent of total speed).

**2026-12-19, `1e42e38`: periodic grid along m (not measured yet).** With an n-fold axis, only the orders m that are multiples of n are non-zero, so the correlation grid repeats every L = slP / gcd(n, slP) points along the third Euler angle. At bandwidth 127 that's 64 of 256 points for Co beta (4-fold) and 128 of 256 for Co alpha (6-fold).
- The spread step, the last real FFT and the peak search now work on one period instead of the whole axis.
- The spread also stops writing the slices k ≥ bwP that the real FFT never read.
- The peak location and its 27 neighbours stay full-grid indices, read from the period grid, so peak interpolation and refinement are unchanged.
- The search is unchanged: every grid value is computed once instead of being repeated 2–4 times. If several copies of the peak tie, the one in the first period is picked; the copies are symmetry-equivalent orientations.
- `TestGpuMath` checks the period grid against the full reference grid at every full-grid point (max relative error about 1e-15), and checks the peak value and neighbourhoods.
- A serial emulation of the new spread kernel matches the formula in 756 cases.
- Estimated gain: about 1.4×, roughly 5,000–6,500 patterns/s on the full scan.

## 3. GPU profile

**Profile of `e8fbe2f`, before the FFT change.** Job 32166464: one H100, bandwidth 127, fast mode, 20 threads, the first 5 rows of the scan (5,265 patterns, 10,530 correlations), 593.9 patterns/s on one GPU (short run, start-up included).

| Step | GPU time | Share | µs per correlation | Launches |
|---|---|---|---|---|
| build pattern tables (GN) | 289.6 ms | 2.1% | 27.5 | 1,328 |
| GEMM (cuBLAS) | 320.4 ms | 2.3% | 30.4 | 21,082 |
| scatter into spectrum | 906.4 ms | 6.5% | 86.1 | 1,328 |
| **FFT (cuFFT)** | **11,727.0 ms** | **83.5%** | **1,113.7** | 31,590 |
| peak search | 335.4 ms | 2.4% | 31.9 | 332 |
| refinement | 470.5 ms | 3.3% | 89.4 per pattern | 1,000 |
| correlation total | 13,578.9 ms | 96.6% | 1,289.5 | |

The top kernel was the strided 2D FFT, `regular_fft<256…>`: 72.6% of all GPU time on its own (21,060 launches, 10,207 ms). Next came the 1D C2R FFT, `vector_fft_symm_c2r` (10.8%), then the scatter kernel (6.5%). `6a1d5d4` targeted the first.

**Profile of `6a1d5d4`, after the FFT change.** Job 32166685, same settings: 1,151.8 patterns/s on one GPU (up from 593.9 on the same short run). The 2D FFT dropped from 1,113.7 to 105.8 µs per correlation. The new `spreadKernel` that came with it was listed under "other kernels" because the script didn't know it yet; it's shown as its own step here.

| Step | GPU time | Share | µs per correlation | Launches |
|---|---|---|---|---|
| build pattern tables (GN) | 291.4 ms | 8.0% | 27.7 | 1,328 |
| GEMM (cuBLAS) | 278.3 ms | 7.6% | 26.4 | 21,082 |
| scatter into spectrum | 172.0 ms | 4.7% | 16.3 | 1,328 |
| **spread into FFT layout** | **897.9 ms** | **24.6%** | **85.3** | 166 |
| FFT (cuFFT) | 1,114.0 ms | 30.5% | 105.8 | 31,590 |
| peak search | 292.8 ms | 8.0% | 27.8 | 332 |
| memset (zeroing spectra) | 80.3 ms | 2.2% | 7.6 | 583 |
| refinement | 476.6 ms | 13.1% | 90.5 per pattern | 1,000 |
| copies host ↔ GPU | 45.7 ms | 1.3% | 8.7 per pattern | 1,021 |
| correlation total | 3,126.9 ms | 85.7% | 297.0 | |
| all GPU work | 3,650.4 ms | 100% | | |

The FFT time is now split across three cuFFT kernels: the 1D C2R along m, `vector_fft_symm_c2r` (639.0 ms, 60.7 µs per correlation); the first pass of the 2D FFT, `regular_fft` (284.1 ms); and its second pass, `vector_fft` (190.9 ms).

Compared with the profile before (`e8fbe2f`):
- Correlation time per correlation fell 4.3×, from 1,289.5 to 297.0 µs.
- All GPU work fell 3.9×, from about 14,060 ms to 3,650 ms.

**Spread kernel rewrite (`b43ce3b`).** The first version of `spreadKernel` used one thread per output element and three 64-bit integer divisions per element. Over the 67 MB grid it writes per correlation, that made it compute bound at 85 µs, when writing 67 MB at the H100's memory speed takes about 35–40 µs (estimate). The new version:
- has each block read the non-zero columns of 8 rows into shared memory;
- then writes those rows contiguously, with a few 32-bit additions per element.

A serial CPU emulation of its index math matches the old formula in 504 cases. Those cover grids whose rows don't divide evenly into tiles, tiles that straddle two patterns, and 1- to 33-fold symmetry. Expected gain: about 45–50 µs per correlation, roughly 15% more patterns/s (estimate). Measured on the full scan: +11.5% (3,739.7 → 4,168.2 patterns/s), a saving of about 27 µs of wall time per correlation per GPU. A new profile would show how far the spread step itself dropped.

**Profile of `b43ce3b`, after the spread rewrite.** Job 32166977, same settings: 1,224.4 patterns/s on one GPU (1,151.8 before). The spread step dropped from 85.3 to 52.3 µs per correlation (−39%). That's less than the estimate of 35–40 µs, so it's still above pure memory speed. The memset and copy lines were missing from this report, so the totals below cover kernels only.

| Step | GPU time | Share | µs per correlation | Launches |
|---|---|---|---|---|
| build pattern tables (GN) | 291.5 ms | 9.2% | 27.7 | 1,328 |
| GEMM (cuBLAS) | 281.4 ms | 8.8% | 26.7 | 21,082 |
| scatter into spectrum | 172.3 ms | 5.4% | 16.4 | 1,328 |
| spread into FFT layout | 550.4 ms | 17.3% | 52.3 | 166 |
| FFT (cuFFT) | 1,113.3 ms | 35.0% | 105.7 | 31,590 |
| peak search | 293.8 ms | 9.2% | 27.9 | 332 |
| refinement | 480.2 ms | 15.1% | 91.2 per pattern | 1,000 |
| correlation total | 2,702.7 ms | 84.9% | 256.7 | |
| all kernels | 3,184.3 ms | 100% | | |

Top kernels:
- the 1D C2R FFT along m, `vector_fft_symm_c2r`: 637.2 ms (20.0%);
- `spreadKernel`: 550.4 ms (17.3%);
- refinement, `evalKernel`: 476.2 ms (15.0%);
- the two passes of the 2D FFT, `regular_fft` and `vector_fft`: 476.1 ms together.

The last FFT along m, the spread that feeds it, and the peak search that reads its output now take 140.5 µs per correlation together, about 55% of the correlation time.

## 4. Accuracy along the way

A speed change only counts if the results stay the same. Latest full GPU regression run on camas, 2026-12-19, on `b43ce3b` (`hpc/regress.slurm`, ALL PASSED). It covers both GPU layout changes, the contiguous FFT (`6a1d5d4`) and the tiled spread kernel (`b43ce3b`). Every number matches the previous run on 2026-12-18, which was on a build from before `6a1d5d4`:

| Check | Result |
|---|---|
| `TestGpuXCorr` double, bw 53 / 68 / 88 / 128 | PASS |
| `TestGpuXCorr --gpu-float`, bw 53 / 88 / 150 | PASS |
| synthetic scans, GPU vs CPU (4 cases) | max 2.958e-6°, median 0° |
| synthetic scans, fast mode vs double GPU (4 cases) | max 2.958e-6°, median 0° |
| synthetic scans, CPU vs ground truth | mean 0.41–0.51°, as the CPU code always gave |
| noisy scan, points more than 3° off: raw / NPAR / NLPAR | 30.17% / 9.333% / 3.667% |
| noisy scan with NLPAR, GPU vs CPU | max 0° |

Along the way:
- A `--gpu-float` run at bandwidth 150 reported 2 of 16 mismatches, off by exactly 90°. Those were symmetry-equivalent orientations of the same peak. `4b4b6e4` made the test count them as matches.
- Building the Wigner tables directly in float overflowed at bandwidth 150. Fast mode builds them in double and rounds once.
- `691c998` and `6a1d5d4` pass `TestGpuMath`, which emulates the new GPU data layout on the CPU and compares it with the reference correlation (max relative error 8e-16).

Run the GPU regression after every GPU change: **Run regression tests (GPU)** in the app, or `sbatch hpc/regress.slurm`.

## 5. Where the time goes now and what's next

With `6a1d5d4` the GPU is still the limit, but the margin is smaller:
- The CPU threads are now busy 31% of the time, up from 10%.
- At bandwidth 127, preparing a pattern on the CPU (image processing, back projection, SHT) runs at about 600 patterns/s per thread. With 20 threads, that puts the CPU ceiling at roughly **12,000 patterns/s** (estimate). The GPU side can get about 3× faster before the CPU becomes the limit.
- Refinement is now about 11% of the GPU-side thread time (115.7 s against 958.5 s), up from 3%.

Candidates, using the `b43ce3b` profile (µs per correlation unless noted):

| Candidate | Current cost | Changes results? | Expected gain |
|---|---|---|---|
| Spread kernel rewrite (done in `b43ce3b`) | 85.3 → 52.3 | no | +11.5% measured |
| Periodic grid along m (done in `1e42e38`, not measured yet): transform, spread and search one period (64 of 256 for Co beta, 128 of 256 for Co alpha) | spread 52.3 + C2R 60.5 + peak 27.9 | same orientations up to symmetry; rounding differs | about 1.4× (estimate) |
| Refinement: contiguous table layout (done in `6f3d157`, not measured yet) | 90.5 per pattern | no (bit-identical) | a few percent (estimate) |
| One batched 2D FFT per batch instead of one launch per pattern | 45.1 | no | small |
| GN tables, peak search, GEMM, scatter | 98.2 together | no | small each |
| Coarse search: index at low bandwidth, refine at full bandwidth, with a safety check | | possibly, rarely; needs validation | about 2.5–4× (estimate) |
| Use 4 GPUs | | no | about 2× (estimate), but the cluster allows 2 per user |

## 6. Reproducing a measurement

1. Build the commit on camas (**Update & build** in the app, or `hpc/build.slurm`).
2. Index the scan with the settings in section 1. The job log ends with the `to index (… pat/s)` line and the time breakdown.
3. For a short test on part of the scan: `hpc/perftest.slurm` (see [README.md](README.md#performance-testing)).
4. Add a row to [perf-history.csv](perf-history.csv) and update this page.
5. Rebuild the PDF copy: `NODE_MODULES=/path/to/node_modules node hpc/perf_pdf.js hpc/PERFORMANCE.md hpc/PERFORMANCE.pdf` (needs Node.js with `marked`, `mermaid` and `playwright`; see the top of `hpc/perf_pdf.js`).
