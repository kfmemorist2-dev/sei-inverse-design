#!/bin/bash
#SBATCH --job-name=sei_LiOH_soft_strain_GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-4%1
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/LiOH_soft_strain_%A_%a.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/LiOH_soft_strain_GPU_v1/run_LiOH_soft_strain_GPU_v1.py --case LiOH_soft_strain_GPU_v1 --index "$SLURM_ARRAY_TASK_ID"
