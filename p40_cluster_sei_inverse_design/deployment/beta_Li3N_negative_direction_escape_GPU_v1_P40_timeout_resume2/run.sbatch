#!/bin/bash
#SBATCH --job-name=sei_beta_escape_P40
#SBATCH --partition=gpu
#SBATCH --gres=gpu:p40:1
#SBATCH --array=0-1%2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=96:00:00
#SBATCH --no-requeue
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/logs/beta_escape_P40_resume2_%A_%a.log
set -euo pipefail
package=<P40_SERVER_ROOT>/sei_inverse_design/deployment/beta_Li3N_negative_direction_escape_GPU_v1_P40_timeout_resume2
python=<P40_SERVER_ROOT>/sei_inverse_design/runtime/p40_CPU_portable_v1_20261105/bin/python
export SEI_VASP_GPU_APPROVAL=<P40_SERVER_ROOT>/sei_inverse_design/runtime/periodic_DFT_approved.json
archive_on_exit() {
    status=$?
    trap - EXIT
    if "$python" "$package/archive_endpoint.py" "$status"; then
        exit "$status"
    fi
    exit 1
}
trap archive_on_exit EXIT
"$python" "$package/run_endpoint.py"
