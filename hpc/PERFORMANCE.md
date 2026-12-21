# GPU indexing performance: history and current state

This page records how fast the GPU indexer is on a real scan and how it got there. Every number comes from a job log run on the WSU Kamiak `camas` partition. Numbers that were estimated rather than measured are marked as estimates. The raw numbers are also in [perf-history.csv](perf-history.csv), one row per run. A PDF copy is in [PERFORMANCE.pdf](PERFORMANCE.pdf).

**Current state (commit `8134e64`, 2026-12-19):**

| | |
|---|---|
| Throughput at bandwidth 127 | **6,050.0 patterns/s** on 2 × H100 PCIe |
| Full scan (1,005,615 patterns) at bandwidth 127 | **166.2 s** to index, 184 s including NPAR averaging |
| Speed-up over the first GPU run at bandwidth 127 | **5.16×** (from 1,171.5 patterns/s); 1.45× over `b43ce3b` |
| Compared with OIM on the same kind of scan (~750 patterns/s) | about **8.1×** |
| Limit | GPU bound: both GPUs busy 100% of the time |
| Accuracy | GPU regression ALL PASSED on `18582ca`, which has the same GPU correlation code (section 4) |
| Search | full search at the full bandwidth; no coarse search, no shortcuts |
| Same build at bandwidth 151 | **3,223.3 patterns/s** (312.0 s), 4.9× the first run at bandwidth 158 |
| Compared with OIM at the same bandwidth (151) | OIM on an RTX 3070 Ti: 166.4 patterns/s, 100.68 min. EMSphInx on 2 × H100: 312.0 s, about **19.4×** faster, on much faster hardware (section 2) |

## 1. Test setup

All the full-scan runs below index the same scan with the same settings. Only the commit, the bandwidth (127, or 151 with the first run at 158) and the thread count change.

| Setting | Value |
|---|---|
| Scan | S11, cobalt, 1053 × 955 hex grid, read as a square grid: **1,005,615 patterns** |
| Patterns | 120 × 120 px, 16 bit, EDAX `.up1` |
| Phases | 2: Co beta (m3m, 4-fold, mirror) and Co alpha (6/mmm, 6-fold, mirror), so **2 correlations per pattern** |
| Averaging | NPAR 7 × 7, done in memory before indexing (not counted in "to index") |
| Bandwidth | two groups: 127 (grid side 256) and 151 (side 308); the first run used 158 (side 315) and is grouped with 151 |
| Precision | fast mode: single-precision cross correlation, double-precision refinement (`--gpu-float`) |
| GPUs | 2 × NVIDIA H100 PCIe 80 GB (sm_90, 114 SMs), node `sn18`; the cluster allows 2 GPUs per user |
| GPU engines | 4 (2 per GPU), batch size 64 |
| CPU threads | 20 (the `0c7e004`, `b43ce3b`, `18582ca` and bandwidth 127 `8134e64` runs used 40; every run is GPU bound, so the thread count should change the speed little) |
| Software | CUDA 12.2.0, gcc 11.5 |

## 2. History

### Throughput over time

Every full-scan run so far, split by bandwidth. The line in each chart is OIM at that bandwidth's baseline.

**Bandwidth 127.** OIM baseline: the ~750 patterns/s figure. Times marked (est.) are patterns ÷ patterns/s.

```mermaid
xychart-beta
    title "Bandwidth 127: full scan throughput (patterns/s; OIM ~750 as the line)"
    x-axis ["OIM ~750", "04eaaf3", "e8fbe2f", "6a1d5d4", "b43ce3b", "8134e64"]
    y-axis "patterns / s" 0 --> 6500
    bar [750, 1171.5, 1249.0, 3739.7, 4168.2, 6050.0]
    line [750, 750, 750, 750, 750, 750]
```

```mermaid
xychart-beta
    title "Bandwidth 127: time to index the full scan (s, lower is better)"
    x-axis ["OIM (est.)", "04eaaf3", "e8fbe2f", "6a1d5d4", "b43ce3b", "8134e64"]
    y-axis "seconds" 0 --> 1400
    bar [1341, 858.4, 805.1, 268.9, 241.3, 166.2]
```

**Bandwidth 151.** `18582ca` and `8134e64` both ran at bandwidth 151. † `0c7e004`, the very first GPU run, was at bandwidth 158 (grid side 315 against 308), the closest to 151, so it's shown here as the starting point; its time is patterns ÷ patterns/s (est.), as its log had no time line. OIM baseline: 166.4 patterns/s on an RTX 3070 Ti, same scan, same bandwidth.

```mermaid
xychart-beta
    title "Bandwidth 151: full scan throughput (patterns/s; OIM 166.4 as the line)"
    x-axis ["OIM, RTX 3070 Ti", "0c7e004 † (bw158)", "18582ca", "8134e64"]
    y-axis "patterns / s" 0 --> 3500
    bar [166.4, 658, 3175.1, 3223.3]
    line [166.4, 166.4, 166.4, 166.4]
```

```mermaid
xychart-beta
    title "Bandwidth 151: time to index the full scan (s, lower is better)"
    x-axis ["OIM, RTX 3070 Ti", "0c7e004 † (est.)", "18582ca, 2x H100", "8134e64, 2x H100"]
    y-axis "seconds" 0 --> 7500
    bar [6040.8, 1528, 316.7, 312.0]
```

### Full-scan runs

Every full-scan run, grouped by bandwidth. Each run is compared only with runs at the same bandwidth: the run before it, the first run in its group, and OIM at that bandwidth.

**Bandwidth 127.** OIM baseline: the earlier ~750 patterns/s figure (settings not recorded).

| Date | Commit | What changed | bw | Threads | Time to index | Patterns/s | vs previous run | vs first run at 127 | vs OIM (~750) |
|---|---|---|---|---|---|---|---|---|---|
| | OIM | spherical indexing on a GPU, EMsoft based (reported) | not recorded | | ~1,341 s (est.) | ~750 | | | 1× |
| 2026-12-18 | `04eaaf3` | GPU port with fast mode, at bandwidth 127 | 127 | 20 | 858.4 s | 1,171.5 | first run at 127 | 1× | 1.56× |
| 2026-12-18 | `e8fbe2f` | skip guaranteed zeros in the GEMMs (`691c998`) | 127 | 20 | 805.1 s | 1,249.0 | **+6.6%** | 1.07× | 1.67× |
| 2026-12-19 | `6a1d5d4` | 2D FFTs on contiguous data | 127 | 20 | 268.9 s | 3,739.7 | **+199% (2.99×)** | 3.19× | 4.99× |
| 2026-12-19 | `b43ce3b` | tiled spread kernel | 127 | 40 ² | 241.3 s | 4,168.2 | **+11.5%** | 3.56× | 5.56× |
| 2026-12-19 | `8134e64` | periodic grid along m (`1e42e38`); refinement layout reverted (`e9ea1e4`) | 127 | 40 | 166.2 s | 6,050.0 | **+45.1%** | 5.16× | 8.07× |

**Bandwidth 151** (with the first run, at 158 ¹). OIM baseline: 166.4 patterns/s on an RTX 3070 Ti, same scan, bandwidth 151.

| Date | Commit | What changed | bw | Threads | Time to index | Patterns/s | vs previous run | vs first run (`0c7e004`) | vs OIM (166.4) ³ |
|---|---|---|---|---|---|---|---|---|---|
| | OIM | spherical indexing on a GPU, EMsoft based, 1 × RTX 3070 Ti (reported) | 151 | | 6,040.8 s (100.68 min) ⁴ | 166.4 | | | 1× |
| 2026-12-18 | `0c7e004` | GPU port with fast mode | 158 ¹ | 40 | ~1,528 s (est.) | 658 | first run | 1× | 3.95× |
| 2026-12-19 | `18582ca` | contiguous FFTs, tiled spread, periodic grid, zero skipping; refinement layout (`6f3d157`, since reverted) | 151 | 40 | 316.7 s | 3,175.1 | **4.83×** | 4.83× | 19.1× |
| 2026-12-19 | `8134e64` | refinement layout reverted (`e9ea1e4`) | 151 | 20 | 312.0 s | 3,223.3 | **+1.5%** (refinement 199.3 → 178.4 s) | 4.90× | 19.4× |

¹ `0c7e004` ran at bandwidth 158 (grid side 315), the closest of the runs to 151 (side 308, about 6% fewer points), so it's in this group. Its patterns/s was reported by the user; the log had no time line, so its time is patterns ÷ patterns/s.

² 40 threads instead of 20. Every run is GPU bound, so the thread count should change the speed little.

³ Different GPUs: OIM ran on one RTX 3070 Ti, EMSphInx on two H100s. See "Compared with OIM".

⁴ OIM indexed 1,005,138 points, 477 fewer than EMSphInx's 1,005,615; the speeds are compared as patterns/s.

### Where the gain over the first run came from

At about the same bandwidth, the code made the GPU indexer **4.90× faster**: from 658 patterns/s for the first run (`0c7e004`, bandwidth 158) to 3,223.3 for `8134e64` at 151. Against OIM at 151 (166.4 patterns/s), that's from 3.95× to 19.4×.

There's no change to the indexing code between `0c7e004` and `04eaaf3`; only the app changed. So, across bandwidths, the gain from the first run to `8134e64` at bandwidth 127 (6,050.0 patterns/s, 9.2×) splits into two parts:

| Source | Patterns/s | Factor |
|---|---|---|
| Settings: bandwidth 158 → 127 (grid side 315 → 256, about 1.9× fewer grid points), 40 → 20 threads | 658 → 1,171.5 | 1.78× |
| GPU code (`691c998`, `6a1d5d4`, `b43ce3b`, `1e42e38`) at bandwidth 127 | 1,171.5 → 6,050.0 | 5.16× |
| Total | 658 → 6,050.0 | 9.19× |

The bandwidth change isn't free. Bandwidth 127 uses fewer spherical harmonics, and the correlation grid is coarser: 1.41° spacing instead of 1.14°, before refinement. That's why the bandwidth 151 group above is the like-for-like comparison with the first run.

### Compared with OIM

EDAX OIM is the indexing software these scans are usually run with. OIM's run here was **spherical indexing on a GPU**, built on EMsoft code (as reported by the user), so it's the same family of algorithm as EMSphInx. That makes the speed comparison much more meaningful than a comparison with Hough indexing would be.

There are two OIM figures, both reported by the user:
- **Same scan, bandwidth 151, on an NVIDIA RTX 3070 Ti: 1,005,138 points, 166.4 patterns/s, 100.68 min in total.** The numbers agree: 1,005,138 ÷ 166.4 ≈ 6,041 s ≈ 100.7 min. This is the like-for-like comparison. OIM indexed 477 fewer points than EMSphInx (1,005,615), so the comparison uses patterns/s.
- An earlier figure of about 750 patterns/s, with bandwidth, GPU and settings not recorded. The bandwidth 127 runs are compared with it, as a guide only.

The first run (`0c7e004`, bandwidth 158) is compared with OIM at 151.

| | OIM, bandwidth 151 | EMSphInx GPU, `8134e64`, bandwidth 151 |
|---|---|---|
| Method | spherical indexing on a GPU, EMsoft based | spherical indexing: full SO(3) cross correlation, then Newton refinement |
| Scan | S11, 1,005,615 patterns | the same |
| Points indexed | 1,005,138 | 1,005,615 |
| Patterns/s | 166.4 | 3,223.3 |
| Time for the scan | 100.68 min (6,040.8 s), total | 312.0 s to index, 338 s with NPAR averaging |
| Speed relative to OIM | 1× | about **19.4×** (patterns/s) |
| GPU | 1 × RTX 3070 Ti (8 GB, about 0.6 TB/s memory bandwidth, spec sheet) | 2 × H100 PCIe 80 GB (about 2.0 TB/s each, spec sheet) |
| Pattern averaging | not recorded | NPAR 7 × 7 |

When EMSphInx passed OIM:
- Bandwidth 151 (OIM at 166.4 patterns/s): `0c7e004` (at 158) 3.95×, `18582ca` 19.1×, `8134e64` 19.4×.
- Bandwidth 127 (OIM ~750 figure): 1.56× at first (`04eaaf3`), now 8.07× (`8134e64`).

**Hardware matters here.** The OIM run had one RTX 3070 Ti; EMSphInx had two H100s. By spec sheet, the two H100s have about 6.6× the memory bandwidth of the 3070 Ti and far more memory, and this workload is mostly limited by memory traffic (FFTs, spread, peak search). Scaled by memory bandwidth alone, 19.4× would be roughly 2.9× (estimate, not a measurement). For a fair software comparison, run EMSphInx on the 3070 Ti machine (the CUDA build supports it), or run OIM on an H100. Even on one H100 the result would be about 9.7× if the two GPUs share the work evenly, as they do here (estimate).

**The confidence index may not be comparable.** EMSphInx writes its cross-correlation value into the CI column of the `.ang` file. How OIM fills CI for spherical indexing isn't recorded here; if it isn't the same quantity, the two CI maps can't be compared number for number. Orientation maps can always be compared, for example by misorientation between the two maps point by point.

Still to record for the OIM run:
- the OIM version;
- the other spherical indexing settings: refinement, pattern size or binning, and averaging;
- the CPU and core count;
- what OIM writes into the CI column.

### How the time was spent in each run

The indexer prints this breakdown at the end of every job. The seconds are summed over all CPU threads. Each thread prepares a pattern on the CPU, waits for a free GPU engine, then waits for the GPU's results.

The first five columns are at bandwidth 127; the last three are the bandwidth 151 group (with `0c7e004` at 158).

| | `04eaaf3` | `e8fbe2f` | `6a1d5d4` | `b43ce3b`, 40 thr | `8134e64`, 40 thr | `0c7e004` bw158, 40 thr | `18582ca` bw151, 40 thr | `8134e64` bw151, 20 thr |
|---|---|---|---|---|---|---|---|---|
| CPU: process + back project + SHT | 1,648.8 s (9.6%) | 1,677.8 s (10.4%) | 1,650.6 s (30.7%) | 1,661.5 s (17.2%) | 1,656.1 s (24.9%) | 3,263.4 s (5.3%) | 2,511.8 s (19.9%) | 2,504.2 s (40.2%) |
| waiting for a free GPU engine | 12,073.0 s (70.4%) | 11,190.1 s (69.5%) | 2,646.1 s (49.2%) | 7,008.8 s (72.7%) | 4,316.3 s (65.0%) | 51,649.0 s (84.6%) | 8,871.8 s (70.1%) | 2,481.3 s (39.8%) |
| GPU: cross correlation + peaks | 3,317.5 s (19.3%) | 3,103.8 s (19.3%) | 958.5 s (17.8%) | 847.9 s (8.8%) | 549.1 s (8.3%) | 5,916.8 s (9.7%) | 1,065.8 s (8.4%) | 1,067.8 s (17.1%) |
| GPU: refinement | 114.3 s (0.7%) | 114.9 s (0.7%) | 115.7 s (2.2%) | 115.6 s (1.2%) | 114.3 s (1.7%) | 190.6 s (0.3%) | 199.3 s (1.6%) | 178.4 s (2.9%) |
| read patterns, peak interpolation, assemble | 3.8 s | 6.9 s | 3.9 s | 4.5 s | 4.5 s | 4.0 s | 4.5 s | 3.8 s |
| GPU engines busy | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| CPU threads busy preparing patterns | 10% | 10% | 31% | 17% | 25% | 5% | 20% | 40% |

All eight runs are GPU bound: the GPUs never wait for the CPU. The CPU's own work stayed the same (about 1,650 s at bandwidth 127, about 600 patterns/s per thread; about 2,500 s at bandwidth 151, about 400 patterns/s per thread). At bandwidth 151, GPU correlation time fell from 5,916.8 s (`0c7e004`, at 158) to about 1,066 s, 5.6× less. With 20 threads, the time spent waiting on the GPU fell by 4.6× from `04eaaf3` to `6a1d5d4`. The `b43ce3b` run had 40 threads, so more of them sat waiting (7,008.8 s); its waiting time isn't comparable with the 20-thread runs. At bandwidth 127, `8134e64` cut the GPU correlation time from 847.9 to 549.1 s (−35%), and refinement stayed at 114.3 s, the same as before the refinement layout change.

### GPU throughput per device

Because every run is GPU bound, the overall rate shows how fast each GPU works through the correlations (2 per pattern). This is wall-clock time per correlation per GPU, with both of the GPU's engines overlapping:

| Commit | bw | GPUs | Patterns/s per GPU | Wall time per correlation per GPU | vs previous run |
|---|---|---|---|---|---|
| **Bandwidth 127** | | | | | |
| `04eaaf3` | 127 | 2 | 586 | 854 µs | first run at 127 |
| `e8fbe2f` | 127 | 2 | 624 | 801 µs | 1.07× |
| `6a1d5d4` | 127 | 2 | 1,870 | 267 µs | 3.00× |
| `b43ce3b` | 127 | 2 | 2,084 | 240 µs | 1.11× |
| `8134e64` | 127 | 2 | 3,025 | 165 µs | 1.45× |
| **Bandwidth 151** | | | | | |
| OIM | 151 | 1 × RTX 3070 Ti | 166.4 | ~3,005 µs | (different GPU) |
| `0c7e004` | 158 | 2 | 329 | ~1,520 µs | first run |
| `18582ca` | 151 | 2 | 1,588 | 315 µs | 4.83× |
| `8134e64` | 151 | 2 | 1,612 | 310 µs | 1.02× |

The ~750 OIM figure isn't in this table because its GPU isn't recorded.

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

**2026-12-19, `6f3d157`: refinement table layout (slower, reverted).** Refinement (`evalKernel`, double precision) was 90.5 µs per pattern in the `6a1d5d4` profile.
- **The change:** the Wigner recursion tables were stored so that neighbouring GPU threads read neighbouring entries, and each warp's loop over the degree j was aligned. The results were bit-identical (checked by `TestGpuMath`).
- **Measured** (profile of `18582ca`): refinement got **slower**, from 91.2 to 100.1 µs per pattern (+10%). The table reads were apparently not the bottleneck; the extra per-sequence state and loop bookkeeping probably cost more than the reads saved.
- **Reverted** in `e9ea1e4`. On the full scan at bandwidth 151, refinement thread time went back down from 199.3 to 178.4 s (`8134e64`).

**2026-12-19, `1e42e38`: periodic grid along m (GPU kernel time −29%).** With an n-fold axis, only the orders m that are multiples of n are non-zero, so the correlation grid repeats every L = slP / gcd(n, slP) points along the third Euler angle. At bandwidth 127 that's 64 of 256 points for Co beta (4-fold) and 128 of 256 for Co alpha (6-fold).
- The spread step, the last real FFT and the peak search now work on one period instead of the whole axis.
- The spread also stops writing the slices k ≥ bwP that the real FFT never read.
- The peak location and its 27 neighbours stay full-grid indices, read from the period grid, so peak interpolation and refinement are unchanged.
- The search is unchanged: every grid value is computed once instead of being repeated 2–4 times. If several copies of the peak tie, the one in the first period is picked; the copies are symmetry-equivalent orientations.
- `TestGpuMath` checks the period grid against the full reference grid at every full-grid point (max relative error about 1e-15), and checks the peak value and neighbourhoods.
- A serial emulation of the new spread kernel matches the formula in 756 cases.
- Estimated gain: about 1.4×. Measured in the profile of `18582ca` (section 3): GPU kernel time per pattern fell from 605 to 431 µs, 1.40× less (refinement excluded: 1.55× less). Full scan at bandwidth 127 (`8134e64`, with the refinement change reverted): 6,050.0 patterns/s against 4,168.2, **1.45× faster**, close to the profile's 1.40×. At bandwidth 151, `18582ca` ran 3,175.1 patterns/s and `8134e64` 3,223.3.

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

**Profile of `18582ca`, after the periodic grid.** Job 32167823, same settings: **1,456.8 patterns/s** on one GPU (1,224.4 before, +19% on this short run with start-up included).

| Step | GPU time | Share | µs per correlation | Before (`b43ce3b`) |
|---|---|---|---|---|
| build pattern tables (GN) | 290.3 ms | 12.2% | 27.6 | 27.7 |
| GEMM (cuBLAS) | 282.1 ms | 11.8% | 26.8 | 26.7 |
| scatter into spectrum | 172.5 ms | 7.2% | 16.4 | 16.4 |
| spread into FFT layout | 160.4 ms | 6.7% | **15.2** | 52.3 |
| FFT (cuFFT) | 731.1 ms | 30.6% | **69.4** | 105.7 |
| peak search | 106.3 ms | 4.5% | **10.1** | 27.9 |
| memset (zeroing spectra) | 77.1 ms | 3.2% | 7.3 | (not reported) |
| refinement | 527.2 ms | 22.1% | 100.1 per pattern | 91.2 per pattern |
| copies host ↔ GPU | 37.5 ms | 1.6% | 7.1 per pattern | (not reported) |
| correlation total | 1,819.8 ms | 76.3% | 172.8 | 256.7 (without memset) |
| all kernels (memset and copies excluded) | 2,271.2 ms | | 431 µs per pattern | 3,184.3 ms, 605 µs per pattern |

The real FFT along m now runs as two plans: length 128 for Co alpha, `vector_fft_symm_c2r<128>` (172.6 ms), and length 64 for Co beta, `vector_fft_c2r<64>` (91.4 ms). Together that's 264 ms, against 637 ms for the full length-256 transform before (−59%). The spread fell 71% and the peak search 64%.

Refinement went up 10% (100.1 against 91.2 µs per pattern) because of the refinement layout change in the same build; that change is reverted. Refinement (22%) is now the largest single step, followed by the GN tables (12%), the 2D FFT (`regular_fft` 11.7% and `vector_fft` 7.9%) and the GEMMs (11.5%).

**Profile at bandwidth 151 (`8134e64`).** Job 32168000: same settings except bandwidth 151 (grid side 308): **1,119.9 patterns/s** on one GPU. This is the reference profile for bandwidth 151; it can't be compared step for step with the bandwidth 127 profiles above.

| Step | GPU time | Share | µs per correlation | Launches |
|---|---|---|---|---|
| build pattern tables (GN) | 502.3 ms | 12.4% | 47.7 | 1,660 |
| GEMM (cuBLAS) | 544.8 ms | 13.5% | 51.7 | 25,066 |
| scatter into spectrum | 289.2 ms | 7.2% | 27.5 | 1,660 |
| spread into FFT layout | 265.1 ms | 6.6% | 25.2 | 166 |
| **FFT (cuFFT)** | **1,274.1 ms** | **31.5%** | **121.0** | 31,590 |
| peak search | 184.7 ms | 4.6% | 17.5 | 332 |
| refinement | 725.9 ms | 18.0% | 137.9 per pattern | 1,056 |
| other kernels (cuFFT `preprocess_kernel`) | 254.5 ms | 6.3% | 48.3 per pattern | 5,265 |
| correlation total | 3,060.3 ms | 75.7% | 290.6 | |
| all kernels | about 4,043 ms | 100% | about 768 µs per pattern | |

Where the FFT time goes at bandwidth 151:
- The 2D FFT over the 308 × 308 planes (`regular_fft<308>`, two passes): 865.2 ms, 82.2 µs per correlation. At 127 it was 45 µs on 256 × 256. The planes are 1.45× bigger, and 308 = 2² · 7 · 11 is a less efficient FFT size than 256.
- The real FFT along m over one period. At side 308 the periods are L = 77 for Co beta (4-fold) and L = 154 for Co alpha (6-fold).
  - Co beta, L = 77 (odd): one kernel, `regular_fft_c2r<77>`, 134.2 ms, 25.5 µs per correlation.
  - Co alpha, L = 154 (even): very likely run by cuFFT as a complex length-77 transform (`regular_fft<77>`, 274.6 ms) plus a separate pass over the data (`preprocess_kernel`, 254.5 ms). Together that's about 100 µs per correlation, 4× the cost of the odd length. This is a reading of the kernel names and launch counts (5,265 each, one per pattern per phase), not confirmed in the timeline.

Refinement at 151 is 137.9 µs per pattern, against 91.2 at 127. Refinement work grows roughly with the cube of the bandwidth, (151/127)³ ≈ 1.7, so this is in line.

## 4. Accuracy along the way

A speed change only counts if the results stay the same. Latest full GPU regression run on camas, 2026-12-19, on the build of `18582ca` (`hpc/regress.slurm`, ALL PASSED). It covers the GPU layout changes: the contiguous FFT (`6a1d5d4`), the tiled spread kernel (`b43ce3b`) and the periodic grid (`1e42e38`). The same run was ALL PASSED on `b43ce3b`. Every number matches the previous run on 2026-12-18, which was on a build from before `6a1d5d4`:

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

Candidates, using the `18582ca` profile at 127 and the `8134e64` profile at 151 (µs per correlation unless noted):

| Candidate | Current cost | Changes results? | Expected gain |
|---|---|---|---|
| Spread kernel rewrite (done in `b43ce3b`) | 85.3 → 52.3 | no | +11.5% measured |
| Periodic grid along m (done in `1e42e38`): transform, spread and search one period (64 of 256 for Co beta, 128 of 256 for Co alpha) | spread + C2R + peak 140.7 → 50.4 | same orientations up to symmetry; regression passes | 1.40× less GPU kernel time; +45.1% on the full scan |
| Refinement: contiguous table layout (`6f3d157`) | 91.2 → 100.1 per pattern | no (bit-identical) | slower, reverted |
| Refinement: other approaches (fewer Newton iterations, precomputed sqrt tables, a different thread layout) | 91.2 per pattern, now 22% | no, if kept in double | unknown; needs study |
| Co alpha real FFT at 151 (length 154 run as 77 + a preprocess pass): compute it a different way, or choose a grid side whose periods are faster FFT sizes (for example 320: periods 80 and 160) | about 100 for Co alpha (bandwidth 151) | a different side length changes the grid slightly; a different method for 154 doesn't | up to about 10% at bandwidth 151 (estimate) |
| 2D FFT size at 151: 308 = 2² · 7 · 11; a side of 320 (2⁶ · 5) has 8% more points but may transform faster | 82.2 (bandwidth 151) | grid changes slightly | unknown; needs a test |
| One batched 2D FFT per batch instead of one launch per pattern | 45.1 | no | small |
| GN tables, GEMM, scatter | 70.8 together | no | small each |
| Coarse search: index at low bandwidth, refine at full bandwidth, with a safety check | | possibly, rarely; needs validation | about 2.5–4× (estimate) |
| Use 4 GPUs | | no | about 2× (estimate), but the cluster allows 2 per user |

## 6. Reproducing a measurement

1. Build the commit on camas (**Update & build** in the app, or `hpc/build.slurm`).
2. Index the scan with the settings in section 1. The job log ends with the `to index (… pat/s)` line and the time breakdown.
3. For a short test on part of the scan: `hpc/perftest.slurm` (see [README.md](README.md#performance-testing)).
4. Add a row to [perf-history.csv](perf-history.csv) and update this page.
5. Rebuild the PDF copy: `NODE_MODULES=/path/to/node_modules node hpc/perf_pdf.js hpc/PERFORMANCE.md hpc/PERFORMANCE.pdf` (needs Node.js with `marked`, `mermaid` and `playwright`; see the top of `hpc/perf_pdf.js`).
