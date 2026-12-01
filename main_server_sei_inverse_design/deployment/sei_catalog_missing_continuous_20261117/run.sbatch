#!/bin/bash
#SBATCH --job-name=sei_catalog_cont_1GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --nice=0
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/sei_catalog_missing_continuous_20261117_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
exec <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/sei_catalog_missing_continuous_20261117/worker.py
