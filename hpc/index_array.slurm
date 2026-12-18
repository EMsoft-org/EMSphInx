#!/bin/bash
# Index many scans (or tiles of one large scan) with a Slurm job array: one array task per namelist,
# each task on its own GPU. This is the recommended way to scale across nodes - there is no MPI.
#
# 1. write one namelist per scan into a list file:  ls scans/*.nml > scans.txt
# 2. submit with the array size matching the list:    sbatch --array=1-$(wc -l < scans.txt)%16 hpc/index_array.slurm scans.txt
#    (%16 = at most 16 tasks running at once)
#SBATCH --job-name=emsphinx-array
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --partition=camas        # WSU Kamiak H100 GPU partition
#SBATCH --output=emsphinx-%A_%a.out
set -euo pipefail

LIST="${1:?usage: sbatch --array=1-N index_array.slurm list.txt}"
EXE="${EMSPHINX_EXE:-$HOME/EMSphInx/build-cuda/IndexEBSD}"
NML="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")"
[[ -n "$NML" ]] || { echo "no entry ${SLURM_ARRAY_TASK_ID} in $LIST"; exit 1; }

# modules: the same ones the build used (names from 'module avail'); EMSPHINX_MODULES=none skips this
EMSPHINX_SRC="${EMSPHINX_SRC:-$HOME/EMSphInx}"
if [[ "${EMSPHINX_MODULES:-}" != none ]]; then
	source "$EMSPHINX_SRC/hpc/modules.sh"
	emsphinx_load_modules "${EMSPHINX_MODULES:-gcc/11.5 cuda/12.2.0 hdf5/1.10.2}" || exit 1
fi

export OMP_NUM_THREADS=1
echo "task ${SLURM_ARRAY_TASK_ID}: $NML on $(hostname) GPU ${CUDA_VISIBLE_DEVICES:-none}"
srun --cpu-bind=cores "$EXE" --gpu --threads="${SLURM_CPUS_PER_TASK}" "$NML"
