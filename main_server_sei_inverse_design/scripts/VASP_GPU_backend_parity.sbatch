#!/bin/bash
#SBATCH --job-name=sei_VASP_GPU_parity
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/VASP_GPU_parity_%j.log
test -n "${SLURM_JOB_ID:-}" || exit 2
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export OMP_NUM_THREADS=2
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/validate_VASP_GPU_backend.py
