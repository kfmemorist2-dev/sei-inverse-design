#!/bin/bash
#SBATCH --job-name=sei_resume_after_gamma
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-5%6
#SBATCH --nice=0
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/sei_resume_gamma_%A_%a.log
set -euo pipefail
cd <MAIN_SERVER_ROOT>/sei_inverse_design
printf '%s  %s\n' '4705ff4a48a9010c021a550cdb0962e1b40a9162396c62e4ae5c4d02d6614c01' 'deployment/gamma_priority_resume_GPU_20261117/full_tasks.json' '9546687dfb4c6f08d49fdf4e3133ee517cab115c8d04d15ed1a5346797186523' 'deployment/gamma_priority_resume_GPU_20261117/worker.py' | sha256sum -c -
QUEUE_TMP="<MAIN_SERVER_ROOT>/sei_inverse_design/deployment/sei_continuous_GPU_20261116/tasks.resume.${SLURM_JOB_ID}.tmp"
cp deployment/gamma_priority_resume_GPU_20261117/full_tasks.json "$QUEUE_TMP"
mv "$QUEUE_TMP" deployment/sei_continuous_GPU_20261116/tasks.json
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
exec <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/gamma_priority_resume_GPU_20261117/worker.py
