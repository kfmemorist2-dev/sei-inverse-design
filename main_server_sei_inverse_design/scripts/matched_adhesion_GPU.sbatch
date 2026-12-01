#!/bin/bash
#SBATCH --job-name=sei_adhesion_GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-2%1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/adhesion_GPU_%A_%a.log
test -n "${SLURM_JOB_ID:-}" || exit 2
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/run_matched_adhesion_GPU.py
