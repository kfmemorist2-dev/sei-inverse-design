#!/bin/bash
#SBATCH --job-name=sei_carbonate_chunked_pilot_GPU
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/sei_carbonate_chunked_pilot_GPU_%j.log
#SBATCH --gres=gpu:1
#SBATCH --exclusive
#SBATCH --exclude=gpu03,gpu04
#SBATCH --no-requeue
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/carbonate_chunked_force_refinement_GPU_v3/run_carbonate_chunked_force_refinement_GPU_v2.py --index 8
