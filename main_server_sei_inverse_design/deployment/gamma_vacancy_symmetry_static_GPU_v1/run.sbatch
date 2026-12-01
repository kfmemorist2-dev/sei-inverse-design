#!/bin/bash
#SBATCH --job-name=sei_gamma_sym
#SBATCH --partition=gpu
#SBATCH --gres=gpu:2
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=2
#SBATCH --time=04:00:00
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/gamma_symmetry_static_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
export SEI_GAMMA_PARITY_MANIFEST=d121c76044d9a147fcf4606ab5fb254761dcf1aab66ea6063656d92704813a09
exec <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/gamma_vacancy_symmetry_static_GPU_v1/run_gamma_vacancy_symmetry_static.py
