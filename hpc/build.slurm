#!/bin/bash
# Update and build EMSphInx on a camas GPU node. The build itself needs no GPU, but on
# Kamiak the CUDA modules can only be loaded on the GPU nodes.
#   sbatch ~/EMSphInx/hpc/build.slurm            # build
#   EMSPHINX_PULL=1 sbatch ~/EMSphInx/hpc/build.slurm   # git pull first
#SBATCH --job-name=emsphinx-build
#SBATCH --partition=camas
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:45:00
#SBATCH --output=emsphinx-build-%j.out
set -euo pipefail

EMSPHINX_SRC="${EMSPHINX_SRC:-$HOME/EMSphInx}"
SRC="$EMSPHINX_SRC"
# modules: the same ones the build used (names from 'module avail'); EMSPHINX_MODULES=none skips this
if [[ "${EMSPHINX_MODULES:-}" != none ]]; then
	source "$EMSPHINX_SRC/hpc/modules.sh"
	emsphinx_load_modules "${EMSPHINX_MODULES:-gcc/11.5 cuda/12.2.0 hdf5/1.10.2}" || exit 1
fi
if command -v h5cc > /dev/null; then export HDF5_ROOT="$(dirname "$(dirname "$(command -v h5cc)")")"; fi
cd "$SRC"
[[ "${EMSPHINX_PULL:-0}" == 1 ]] && git pull --ff-only
git log --oneline -1
hpc/build.sh "${EMSPHINX_BUILD:-$SRC/build-cuda}"
