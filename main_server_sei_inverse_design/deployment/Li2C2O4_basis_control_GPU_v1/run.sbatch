#!/bin/bash
#SBATCH --job-name=sei_oxalate_basis
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=56G
#SBATCH --time=08:00:00
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/oxalate_basis_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
export SEI_REPLAY_MANIFEST_SHA256=8d99de701de36fb4b7aa15b1bc9e4df659a3570c5549945ef65f100eefb205a7
python=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python
exec /usr/bin/time -v "$python" <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/Li2C2O4_basis_control_GPU_v1/run_oxalate_basis_control.py
