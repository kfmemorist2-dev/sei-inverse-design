#!/bin/bash
#SBATCH --job-name=sei_migration_checkpoint
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/migration_checkpoint_%j.log
test -n "${SLURM_JOB_ID:-}" || exit 2
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/checkpoint_cancelled_GPU_CPU_jobs.py
