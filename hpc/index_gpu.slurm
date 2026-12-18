#!/bin/bash
# Index one EBSD scan on a single node with one or more GPUs.
#
# submit: sbatch hpc/index_gpu.slurm path/to/scan.nml
#
# Adjust partition / account / gres names for your site. CPU threads do the image processing and
# spherical harmonic transforms that feed the GPUs; ~20 CPU cores per GPU (camas nodes: 4x H100, 80 cores) keeps the GPU busy.
#SBATCH --job-name=emsphinx
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:2
#SBATCH --cpus-per-task=40
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --partition=camas        # WSU Kamiak H100 GPU partition
#SBATCH --output=emsphinx-%j.out
set -euo pipefail

NML="${1:?usage: sbatch index_gpu.slurm scan.nml}"
EXE="${EMSPHINX_EXE:-$HOME/EMSphInx/build-cuda/IndexEBSD}"

# modules: the same ones the build used (names from 'module avail'); EMSPHINX_MODULES=none skips this
EMSPHINX_SRC="${EMSPHINX_SRC:-$HOME/EMSphInx}"
if [[ "${EMSPHINX_MODULES:-}" != none ]]; then
	source "$EMSPHINX_SRC/hpc/modules.sh"
	emsphinx_load_modules "${EMSPHINX_MODULES:-gcc/11.5 cuda/12.2.0 hdf5/1.10.2}" || exit 1
fi

export OMP_NUM_THREADS=1   # EMSphInx uses its own thread pool

echo "node: $(hostname), GPUs: ${CUDA_VISIBLE_DEVICES:-none}, CPUs: ${SLURM_CPUS_PER_TASK}"
nvidia-smi -L || true

# --gpu uses every GPU Slurm assigned (CUDA_VISIBLE_DEVICES); --threads sets the CPU worker count
srun --cpu-bind=cores "$EXE" --gpu --threads="${SLURM_CPUS_PER_TASK}" "$NML"
