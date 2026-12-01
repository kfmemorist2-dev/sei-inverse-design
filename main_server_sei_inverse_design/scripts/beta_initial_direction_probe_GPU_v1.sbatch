#!/bin/bash
#SBATCH --job-name=sei_beta_initial_curvature
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-4%2
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/beta_initial_curvature_%A_%a.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
archive_on_exit() {
 status=$?
 trap - EXIT
 <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_beta_direction_probe_v1.py "$status"
 exit "$status"
}
trap archive_on_exit EXIT
<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/beta_Li3N_initial_direction_probe_GPU_v1/run.py
