#!/bin/bash
#SBATCH --job-name=sei_binary_texture
#SBATCH --partition=node1,node3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/sei_binary_texture_%j.log
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd <MAIN_SERVER_ROOT>/sei_inverse_design
mkdir -p campaigns/sei_binary_texture_recheck_v1
exec runtime/chunked_recovery_env_v3/bin/python deployment/sei_binary_texture_recheck_v1/recheck_SEI_binary_texture.py solve "campaigns/sei_binary_texture_recheck_v1/job_${SLURM_JOB_ID}.json"
