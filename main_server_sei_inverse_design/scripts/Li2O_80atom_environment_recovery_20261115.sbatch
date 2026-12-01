#!/bin/bash
#SBATCH --job-name=sei_Li2O_80atom_endpoints
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-1%2
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/Li2O_80atom_%A_%a.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
archive_on_exit() {
    worker_status=$?
    trap - EXIT
    set +e
    <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_Li2O_3x3x3_strict_endpoints_GPU_v1.py "$worker_status"
    archive_status=$?
    if [ "$worker_status" -ne 0 ]; then exit "$worker_status"; fi
    exit "$archive_status"
}
trap archive_on_exit EXIT
<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/Li2O_3x3x3_strict_endpoints_GPU_v1/run_Li2O_3x3x3_strict_endpoints_GPU_v1.py
