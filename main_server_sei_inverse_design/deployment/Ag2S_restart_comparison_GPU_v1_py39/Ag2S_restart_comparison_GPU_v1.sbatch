#!/bin/bash
#SBATCH --job-name=sei_Ag2S_restart_cmp
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-2%1
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/Ag2S_restart_%A_%a.log
set -euo pipefail
package=<MAIN_SERVER_ROOT>/sei_inverse_design/deployment/Ag2S_restart_comparison_GPU_v1_py39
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
"$python_bin" "$package/run_Ag2S_restart_comparison.py"
