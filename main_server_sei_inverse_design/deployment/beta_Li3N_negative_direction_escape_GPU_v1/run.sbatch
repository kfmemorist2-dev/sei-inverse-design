#!/bin/bash
#SBATCH --job-name=sei_beta_escape
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-1%1
#SBATCH --mem=56G
#SBATCH --time=24:00:00
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/beta_escape_%A_%a.log
set -euo pipefail
package=<MAIN_SERVER_ROOT>/sei_inverse_design/deployment/beta_Li3N_negative_direction_escape_GPU_v1
python_bin=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
archive_on_exit() {
    status=$?
    trap - EXIT
    if "$python_bin" "$package/archive_endpoint.py" "$status"; then
        exit "$status"
    fi
    exit 1
}
trap archive_on_exit EXIT
"$python_bin" "$package/run_endpoint.py"
