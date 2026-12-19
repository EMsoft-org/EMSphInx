# EMSphInx on GPUs / HPC

This fork adds a CUDA backend to `IndexEBSD`. The expensive part of spherical indexing is the
SO(3) cross-correlation: one 3D FFT of size `slP^3` (slP ≈ 2·bandwidth) per pattern and phase,
followed by peak finding and, optionally, Newton refinement. All of that now runs on the GPU. The
CPU threads only do image processing and the forward spherical harmonic transform for each pattern.

> Prefer clicking to typing? [mac/README.md](../mac/README.md) describes a Mac app that logs in, uploads,
> submits, monitors and downloads jobs for you, and can install or update the build on the cluster.

## What runs where

| Stage | Backend |
|---|---|
| Pattern read, background / CLAHE processing, back projection | CPU threads |
| Spherical harmonic transform of the pattern | CPU threads (FFTW) |
| Fill the cross-correlation spectrum for each phase | GPU (cuBLAS batched GEMM + scatter kernel) |
| Inverse 3D FFT | GPU (cuFFT, using the same separable symmetry-pruned plan as the CPU code) |
| Max-correlation search (normalized or unnormalized) | GPU |
| Sub-voxel peak interpolation | CPU (27 values copied back for each pattern) |
| Newton refinement (`refine = .true.`) | GPU (one thread block per orientation) |
| Pseudo-symmetry checks | GPU (refinement jobs) |
| Results / output files | CPU, in the same order as the CPU code path |

The GPU results match the CPU results to rounding error (double precision throughout, no fast
math). `TestGpuXCorr` checks this.

### Fast mode (`--gpu-float`)

`--gpu-float` computes the cross-correlation grid in single precision: the batched GEMMs, the
inverse 3D FFT and the peak search. Everything that sets the precision of the result stays in
double precision. That covers the Wigner tables and per-phase tables, which are built in double
and rounded once, the pattern spectra (computed on the CPU) and the Newton refinement.

The grid is where nearly all the GPU time goes. In single precision it moves half the data and uses
the faster arithmetic, so expect roughly 2× on an H100 and much more on GPUs with slow double
precision. Single precision also halves the grid memory, so larger batches fit at high bandwidth.

Accuracy: rounding in a length-N FFT is about √(log₂N)·2⁻²⁴ ≈ 3×10⁻⁷ of the grid's magnitude, even at
bw 150 (N ≈ 300³). That shifts the interpolated peak by about 10⁻⁴ of a grid cell. This is far below
pattern noise, and refinement in double precision removes it. Only points whose two best candidates
score within about 10⁻⁶ of each other can change: these are near-ties between phases or
pseudo-symmetric variants. The regression suite compares `--gpu-float` with the double precision GPU
result on every synthetic configuration and on your own scans.

## Building

Requirements: CMake ≥ 3.18 (≥ 3.24 for `CMAKE_CUDA_ARCHITECTURES=native`), a C++14 compiler, and a
CUDA toolkit ≥ 11 (with cuFFT and cuBLAS).

```bash
module load cmake gcc cuda fftw hdf5     # site specific
hpc/build.sh $HOME/EMSphInx/build-cuda   # or: hpc/build.sh <dir> "80-real;90"
```

The equivalent plain CMake command:

```bash
cmake -S . -B build-cuda -DCMAKE_BUILD_TYPE=Release \
      -DEMSPHINX_BUILD_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES="80-real;90" \
      -DEMSPHINX_BUILD_FFTW=OFF -DEMSPHINX_BUILD_HDF5=OFF   # with FFTW_ROOT / HDF5_ROOT set
cmake --build build-cuda -j --target IndexEBSD
```

* `-DEMSPHINX_BUILD_CUDA=OFF` (the default) builds the original CPU-only program. In that build the
  GPU options report "built without CUDA".
* The system FFTW and HDF5 are found through `FFTW_ROOT` / `HDF5_ROOT`. EasyBuild's `EBROOTFFTW` /
  `EBROOTHDF5` and the usual `*_DIR` / `*_HOME` variables also work. Without them, both libraries
  are downloaded and built from source, which needs internet access on the build node.
* Architectures: 70 = V100, 80 = A100, 86 = A40/RTX A6000, 89 = L40S, 90 = H100/GH200. The default
  `70-real;80-real;90` also embeds PTX, so newer GPUs can JIT-compile it.

## Validating on your system

Run these on a GPU node:

```bash
build-cuda/test/TestGpuMath           # CPU-only check of the GPU math (no GPU needed)
build-cuda/test/TestGpuBatch          # CPU-only check of the batched indexing driver
build-cuda/test/TestGpuXCorr 53 256   # GPU vs CPU correlation + refinement, prints throughput
build-cuda/test/TestGpuXCorr 88 128   # larger bandwidth
```

`TestGpuXCorr` exits with 0 on a pass, 1 on a failure, and 77 when it finds no GPU.

## Master patterns (SHT database)

The [SHT master pattern database](https://github.com/EMsoft-org/SHTdatabase) is included in the
repository (`SHTdatabase-master/`), so you don't need to copy `.sht` files next to every scan. In
the namelist, give just the file name:

```
masterfile = 'Ni (nickel) [A1] {20kV}.sht',
```

`IndexEBSD` looks for each `masterfile` in this order:
1. as an absolute path;
2. in `ipath` (the original behavior, so your own `.sht` files still take priority);
3. in the folders listed in the environment variable `EMSPHINX_SHT_DB` (separate several with `:`),
   first as a relative path and then by file name anywhere below each folder;
4. in `SHTdatabase-master/` of the source tree the program was built from.

The full path it found is printed at the start of the run ("File Name"). Names must match
exactly, including spaces and brackets. To find the right one:

```bash
find ~/EMSphInx/SHTdatabase-master -name "*nickel*20kV*"
```

If a name isn't found, the error lists every place that was searched. If the database is moved
after building, set `EMSPHINX_SHT_DB` to its new location.

## Neighbor pattern averaging (NPAR / NLPAR)

Noisy patterns index better after averaging each one with its neighbors in the scan. `IndexEBSD`
can do this as a first step, on the CPU threads, before indexing on the GPU.

| Method | What it does | Default window |
|---|---|---|
| NPAR (Wright et al. 2015) | plain mean of the neighborhood | 3×3 |
| NLPAR (Brewick, Rowenhorst & Wright 2019) | mean weighted by how similar each neighbor's pattern is, so patterns from other grains get little weight and grain boundaries stay sharp | 7×7 |

Turn it on in the namelist (lines must start with exactly one space):
```
 nlpar      = 3,
 nlparlambda= 0.7,
```
or `npar = 1,`. Alternatively, on the command line: `--nlpar`, `--nlpar=2`, `--nlpar-lambda=0.9`,
`--npar`, or `--no-average` to ignore the namelist setting. The number is the window half width
(1 → 3×3, 2 → 5×5, 3 → 7×7). `nlparlambda` sets how readily dissimilar neighbors are still
averaged in: larger values smooth more.

The averaged patterns are kept in memory and indexed from there, so no file is written. To keep
them, set `parfile = 'name.up2'`: they are then written to `opath` under that name. Such a file is
16 bit, so twice the size of 8-bit `.up1` input, which can fill a home directory quota. To index the
same averaged patterns again, for example with another bandwidth, set `patfile` to that `.up2` and
turn averaging off. With a `roimask`, only points inside the region are averaged, though their
neighbors outside it are still used.

Averaging holds all patterns in memory at their stored size (1 byte per pixel for `.up1`), plus
the 16-bit average: about 3x the size of an 8-bit pattern file in total. The log prints the
amounts. Request enough memory (`--mem`); the Mac app does this automatically.

On a simulated scan with heavy noise (`hpc/regress.sh` checks this every run), the share of points
misindexed by more than 3° went from 30 % without averaging to 9 % with NPAR and 4 % with NLPAR. NPAR's
remaining errors are mostly at grain boundaries, where it mixes patterns from two grains.

The NLPAR weights follow the published method: noise is estimated from each pattern's nearest
neighbor, distances are noise normalized, and the weight is `exp(-max(d, 0) / lambda^2)`. Results
are close to, but not bit-for-bit the same as, other implementations such as PyEBSDIndex.

## Hexagonal grid scans

EDAX/TSL hex scans alternate rows of `NCOLS_ODD` and `NCOLS_EVEN` points. EDAX `.up1`/`.up2`
files store such a scan as a uniform raster: every row holds the shorter row length of
patterns (`NROWS x min(NCOLS_ODD, NCOLS_EVEN)` patterns in all). IndexEBSD indexes it as that
square grid, with the y step equal to the hex row spacing. The output `.ang` is a square grid.

The pattern count picks the layout. Files that keep every hex point (rows alternating between
the two lengths) or pad every row to the longer length are also read; the extra point of each
long row is skipped.

There are two ways to set it up:

- `scandims = 'scan.ang'`: a hex `.ang` is detected automatically.
- Numbers: `scandims = <shorter row length>, NROWS, XSTEP, YSTEP` plus
  `hexgrid = NCOLS_ODD, NCOLS_EVEN`. The Mac app writes this form.

No converted copy of the pattern file is made. The patterns are remapped as they are read,
including in the NPAR/NLPAR pre-pass.

## Regression testing

`hpc/regress.sh` runs every check in one go and prints a PASS / FAIL / SKIP table. Run it on a GPU
node; without a GPU, the GPU checks are skipped.

```bash
hpc/regress.sh build-cuda                       # built-in checks + synthetic scan
hpc/regress.sh build-cuda -- myscan.nml         # ... plus GPU vs CPU on your own scan
sbatch hpc/regress.slurm myscan.nml             # the same as a Kamiak camas job
```

| Check | Compares | Passes when |
|---|---|---|
| `TestGpuMath`, `TestGpuBatch` | GPU math and batching logic, run on the CPU, vs the original code | errors at rounding level |
| `TestGpuXCorr` (bw 53, 68, 88, 128) | GPU vs CPU correlation and refinement | < 1 % of orientations differ by more than 1e-6 |
| `TestGpuXCorr ... float` (bw 53, 88, 150) | mixed precision GPU vs CPU correlation and refinement | < 1 % of orientations differ by more than 1e-3 rad (correlation within 1e-4, 1e-5 refined) |
| synthetic scan, CPU vs truth | indexing of a simulated EDAX scan (`MakeTestScan`, Ni master pattern) vs the orientations it was simulated from | ≥ 95 % within 2° |
| synthetic scan, GPU vs CPU | `IndexEBSD --gpu` vs `--cpu` output `.ang` | ≥ 99.5 % within 0.01°, quality metric within 1e-3 |
| synthetic scan, GPU fast mode | `IndexEBSD --gpu --gpu-float` vs `--gpu` | ≥ 99.5 % within 0.1°, quality metric within 1e-3 |
| noisy synthetic scan | misindexed points without averaging, with NPAR and with NLPAR | NPAR and NLPAR both reduce them, NLPAR at least as much as NPAR |
| synthetic scan, CPU vs baseline | this build vs another `IndexEBSD` (`--baseline=`) | identical within 0.001° |
| your scans (`-- a.nml b.nml`) | GPU vs CPU, and `--gpu-float` vs GPU, on real data | same as the synthetic scan checks above |

The synthetic scan is run with normalized and unnormalized correlation, each with and without
refinement. Your own scans are indexed into a temporary folder, so your files are not touched. Use
`roimask` to keep them short, because the CPU run is slow. Add `--keep` to keep the outputs and log
for inspection.

`CompareMaps a.ang b.ang [tolDeg] [maxFrac]` is the comparison tool on its own. It accounts for
crystal symmetry and works with any two `.ang`, `.ctf` or EMSphInx `.h5` maps of the same scan, for
example to compare EMSphInx with OIM's own indexing.

## Performance testing

Measured speed over time, the current time breakdown and the next tuning candidates are in [PERFORMANCE.md](PERFORMANCE.md).

Every GPU job log ends with a time breakdown after the `pat/s` line: time spent reading patterns, preparing
them on the CPU (image processing, back projection, spherical harmonic transform), waiting for a GPU, in the
GPU cross correlation and in refinement, how busy the GPU and the CPU threads were, and whether the job was
**CPU bound** or **GPU bound**.

`hpc/perftest.slurm` measures this for several settings on one of your own scans (any namelist the app wrote,
e.g. `~/emsphinx-scans/myscan/myscan.nml`; your files are not changed):

```bash
sbatch ~/EMSphInx/hpc/perftest.slurm ~/emsphinx-scans/myscan/myscan.nml
sbatch --export=ALL,BWS="120 150 180",THREADS="20 40" ~/EMSphInx/hpc/perftest.slurm ~/emsphinx-scans/myscan/myscan.nml
```

It indexes the first rows of the scan (about `PATTERNS`=20000 patterns) for every combination of `BWS`
(default `128 158`), `MODES` (`double float`), `THREADS` (`20 40`) and `STREAMS` (GPU work queues, `2`),
with averaging off unless `AVERAGE=1`, and prints a table at the end of `emsphinx-perf-<jobid>.out`
(also saved as `perftest.csv` in a `perftest-<jobid>` folder next to the namelist):

```
  bw mode     thr str     pat/s  CPU prep  wait GPU  GPU corr  GPU refn  GPU on  CPU on  limited by
 158 double    20   2      ....     ....%     ....%     ....%     ....%    ...%    ...%  GPU bound
```

CPU bound means more threads (or moving the CPU preparation to the GPU) would make it faster; GPU bound
means fast mode and GPU-side changes would. A bandwidth above what the master pattern file holds shows
as FAILED with the reason.

### GPU profile: where the GPU time goes

With `PROFILE=only` the script indexes one setting under NVIDIA Nsight Systems (`nsys`, part of the
CUDA toolkit) and prints the GPU time of each step of the pipeline. `PROFILE=1` adds this profile after
the normal table. A few thousand patterns are enough:

```bash
sbatch --export=ALL,PROFILE=only,BWS=127,MODES=float,THREADS=20,PATTERNS=5000 ~/EMSphInx/hpc/perftest.slurm ~/emsphinx-scans/myscan/myscan.nml
```

```
GPU time by step (summed over the GPU's work queues; 5265 patterns, 10530 correlations = patterns x phases)
  step                           total ms   share   us / corr.   launches
  build pattern tables (GN)      ...
  GEMM (cuBLAS)                  ...
  scatter into spectrum          ...
  FFT (cuFFT)                    ...
  peak search                    ...
  memset (zeroing spectra)       ...
  correlation total              ...
Top kernels:
  ...
```

The `.nsys-rep` file in the `perftest-<jobid>` folder opens in the Nsight Systems GUI for the full timeline.
If the job says nsys was not found, load Kamiak's Nsight Systems module (if it has one) with `EMSPHINX_MODULES`.

## Running

```
IndexEBSD [--gpu | --cpu] [--gpus=0,1] [--gpu-batch=N] [--gpu-streams=N] [--gpu-float] [--threads=N] scan.nml
```

* If a GPU is present, the GPU is the default. `--cpu` forces the original code path.
* `--gpus=` takes ordinals relative to `CUDA_VISIBLE_DEVICES`, which Slurm sets for you. The default
  is every visible GPU.
* `--threads=N` overrides the namelist `nthread`. `nthread = 0` / `--threads=0` now means every CPU
  in the process' affinity mask (that is, the cores Slurm allocated), not every core in the node.
* `--gpu-batch=N` sets the number of patterns correlated at once. By default it is chosen from free
  GPU memory, capped at 64. In GPU mode, a namelist `batchsize ≤ 0` means "use the GPU batch size".
* `--gpu-streams=N` sets the number of independent engines (CUDA stream + workspace) per GPU. The
  default is 2, so one batch's host-side work overlaps another's GPU work.
* `--gpu-float` is fast mode: the cross-correlation grid is computed in single precision, and
  refinement stays in double (see above). The job log says which precision was used
  (`GPU Precision`).

### Slurm

* `hpc/index_gpu.slurm`: one scan on one node with one or more GPUs.
  `sbatch hpc/index_gpu.slurm scan.nml`
* `hpc/index_array.slurm`: many scans as a job array, one GPU per scan. This is how to scale to
  many nodes.
  `ls scans/*.nml > scans.txt; sbatch --array=1-$(wc -l < scans.txt)%16 hpc/index_array.slurm scans.txt`

* `hpc/kamiak.slurm`: ready-made version for the `camas` H100 partition on WSU Kamiak.

Set `EMSPHINX_EXE` to point to your `IndexEBSD`. Then adjust `--partition` / `--account` / `--gres`
for your site.

**CPU:GPU ratio.** Each pattern needs one forward SHT on the CPU and `phases × slP³` work on the
GPU. At high bandwidth the GPU dominates, and 4–8 cores per GPU are enough. At low bandwidth
(bw ≲ 60), use 12–16 cores per GPU. If `nvidia-smi` shows low utilisation, request more CPUs per GPU
or raise `--gpu-streams`.

**Multi-node.** There is no MPI layer. Indexing is embarrassingly parallel, so to spread one very
large scan across nodes, split it into regions of interest (the namelist `roimask`) or tiles, and
submit them as a job array.

## GPU memory

Each engine holds a workspace for every pattern in its batch: the complex spectrum, the real
correlation cube, and the GEMM buffers. Each GPU also holds per-phase reference data. Approximate
figures in double precision:

| bandwidth | slP (FFT size) | per pattern in batch | per phase |
|---:|---:|---:|---:|
| 53  | 105 | 16 MiB  | 6.7 MiB |
| 68  | 135 | 33 MiB  | 14 MiB |
| 88  | 175 | 69 MiB  | 31 MiB |
| 128 | 256 | 210 MiB | 97 MiB |
| 180 | 360 | 569 MiB | 268 MiB |

The automatic batch size uses about 75 % of free memory, divided among the engines on that GPU. On
a 40 GB A100 at bw = 88 with 2 streams, that is about 64 patterns per batch per stream. At
bw = 180, use `--gpu-streams=1` on 16 GB cards.

## Code map

| Path | Contents |
|---|---|
| `include/gpu/xcorr_math.hpp` | `__host__ __device__` math shared by the kernels and the CPU tests (spectrum fill, Wigner recursion, Newton step) |
| `include/gpu/xcorr_gpu.hpp` | CUDA-free API: `DeviceData`, `Engine` (correlate a batch / refine jobs) |
| `src/gpu/xcorr_gpu.cu` | kernels, cuFFT / cuBLAS orchestration |
| `src/gpu/xcorr_stub.cpp` | stub used when CUDA is disabled |
| `include/gpu/host.hpp` | host-side table construction and peak interpolation |
| `include/gpu/indexer_gpu.hpp` | `EnginePool` (multi-GPU, multi-stream) and `BatchIndexer` (drop-in for `Indexer::indexImage` on batches) |
| `include/modality/ebsd/idx.hpp` | GPU work items for `IndexEBSD` |
| `test/gpu/*` | validation programs described above |
| `include/modality/ebsd/nlpar.hpp` | NPAR / NLPAR pattern averaging |
| `test/regress/*`, `hpc/regress.sh` | synthetic scan generator, map comparison, regression driver |

## Limitations

* Only `IndexEBSD` (the command line indexer) uses the GPU. The GUI and `MasterXcorr` are unchanged.
* Patterns flagged for refinement only (the namelist refinement of an existing map) are refined on
  the CPU.
* Single precision is compiled into the library but not exposed. The indexer runs in double
  precision so that its results match the CPU code.
