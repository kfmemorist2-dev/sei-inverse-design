#!/bin/bash
#SBATCH --job-name=sei_portable_parity
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/portable_probe_%j.log
set -o pipefail
test -n "${SLURM_JOB_ID:-}" || exit 2
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=''
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/prepare_portable_probe.py
