#!/bin/bash
# EMSphInx GPU indexing on WSU Kamiak, "camas" GPU partition (nodes with 4x NVIDIA H100 + 80 cores).
# GPU jobs on camas have priority and are not preempted.
#
# submit from the folder holding your namelist:
#   sbatch ~/EMSphInx/hpc/kamiak.slurm scan.nml [IndexEBSD options, e.g. --nlpar]
#
# Before first use, on a login node, check partition and module names:
#   sinfo -p camas -o "%P %N %G"       (the gres string, e.g. gpu:h100:4)
#   module avail cuda gcc cmake fftw hdf5
#SBATCH --job-name=emsphinx
#SBATCH --partition=camas
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=emsphinx-%j.out
set -euo pipefail

NML="${1:?usage: sbatch kamiak.slurm scan.nml}"
EXE="${EMSPHINX_EXE:-$HOME/EMSphInx/build-cuda/IndexEBSD}"

# modules: the same ones the build used (names from 'module avail'); EMSPHINX_MODULES=none skips this
EMSPHINX_SRC="${EMSPHINX_SRC:-$HOME/EMSphInx}"
if [[ "${EMSPHINX_MODULES:-}" != none ]]; then
	source "$EMSPHINX_SRC/hpc/modules.sh"
	emsphinx_load_modules "${EMSPHINX_MODULES:-gcc/11.5 cuda/12.2.0 hdf5/1.10.2}" || exit 1
fi

export OMP_NUM_THREADS=1
echo "node: $(hostname), GPUs: ${CUDA_VISIBLE_DEVICES:-none}, CPUs: ${SLURM_CPUS_PER_TASK}"
nvidia-smi -L || true

shift
srun --cpu-bind=cores "$EXE" --gpu --threads="${SLURM_CPUS_PER_TASK}" "$@" "$NML"   # extra arguments after the namelist are passed to IndexEBSD
