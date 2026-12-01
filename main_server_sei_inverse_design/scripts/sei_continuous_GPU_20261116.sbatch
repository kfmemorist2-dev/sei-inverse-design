#!/bin/bash
#SBATCH --job-name=sei_continuous_GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-5%6
#SBATCH --nice=0
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/sei_continuous_%A_%a.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/sei_continuous_GPU_20261116/worker.py
