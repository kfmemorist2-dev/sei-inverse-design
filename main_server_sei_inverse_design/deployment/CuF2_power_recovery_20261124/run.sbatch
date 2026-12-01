#!/bin/bash
#SBATCH --job-name=sei_CuF2_resume
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-5%2
#SBATCH --mem=63000M
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/sei_CuF2_resume_%A_%a.log
set -euo pipefail
cd <MAIN_SERVER_ROOT>/sei_inverse_design
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
exec runtime/chunked_recovery_env_v3/bin/python deployment/CuF2_power_recovery_20261124/run_crystal_cohort_level1_GPU_v1.py
