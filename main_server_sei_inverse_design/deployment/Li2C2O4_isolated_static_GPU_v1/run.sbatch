#!/bin/bash
#SBATCH --job-name=sei_oxalate_replay
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=56G
#SBATCH --time=08:00:00
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/oxalate_static_replay_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
export SEI_REPLAY_MANIFEST_SHA256=d4591728877bf275031a3f6510870f0ecd565eadc71d823953e6732577c3c439
python=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python
exec /usr/bin/time -v "$python" <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/Li2C2O4_isolated_static_GPU_v1/oxalate_clamped_replay_gpu.py
