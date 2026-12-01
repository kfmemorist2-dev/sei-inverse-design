#!/bin/bash
#SBATCH --job-name=sei_beta_sigma_cpu
#SBATCH --partition=node1,node3
#SBATCH --array=0-4%2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:45:00
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/SEI_beta_sigma_%A_%a.log
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exec <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/beta_ionic_requirement_cpu_v1/run_beta_ionic_requirement_cpu.py     <MAIN_SERVER_ROOT>/sei_inverse_design/campaigns/beta_ionic_requirement_cpu_v1/array_"$SLURM_ARRAY_JOB_ID"
