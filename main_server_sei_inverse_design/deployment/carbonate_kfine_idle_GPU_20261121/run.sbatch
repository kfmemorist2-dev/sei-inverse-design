#!/bin/bash
#SBATCH --job-name=sei_carbonate_kfine
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-1%2
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/sei_carbonate_kfine_%A_%a.log
set -euo pipefail
cd <MAIN_SERVER_ROOT>/sei_inverse_design
printf '%s  %s\n' '82b6faba856e3ffc42b0c2a3c42d87c86c7399c2d14bc5d0e4a4a697ad4f29ac' 'deployment/carbonate_kfine_idle_GPU_20261121/worker.py' 'd8bbc46d7a9cb092ada131e15084c7849008e53c0d9486db9fa560f9c1e3f9c7' 'deployment/carbonate_kfine_idle_GPU_20261121/tasks.json' | sha256sum -c -
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
exec <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/carbonate_kfine_idle_GPU_20261121/worker.py
