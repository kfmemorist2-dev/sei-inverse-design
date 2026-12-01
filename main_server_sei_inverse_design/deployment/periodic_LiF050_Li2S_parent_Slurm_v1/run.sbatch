#!/bin/bash
#SBATCH --job-name=sei_LiF_Li2S_parent
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=56G
#SBATCH --time=48:00:00
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/periodic_LiF_Li2S_parent_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
export SEI_PERIODIC_PARENT_MANIFEST_SHA256=791632348af70e0eff1e0c2795c3905157e7d6ee2853da4a5cc0180ac162fcd2
exec /usr/bin/time -v <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/periodic_LiF050_Li2S_parent_Slurm_v1/run_periodic_LiF_Li2S_parent.py
