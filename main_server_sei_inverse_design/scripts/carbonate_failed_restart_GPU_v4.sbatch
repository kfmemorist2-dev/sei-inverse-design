#!/bin/bash
#SBATCH --nice=0
#SBATCH --array=18,22%2
#SBATCH --job-name=sei_carbonate_failed_restart_GPU
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/sei_carbonate_failed_restart_GPU_%A_%a.log
#SBATCH --gres=gpu:1
#SBATCH --no-requeue
set -euo pipefail
archive_on_exit() {
    worker_status=$?
    trap - EXIT
    set +e
    <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_carbonate_failed_restart_GPU_v4.py "$worker_status"
    archive_status=$?
    if [ "$worker_status" -ne 0 ]; then exit "$worker_status"; fi
    exit "$archive_status"
}
trap archive_on_exit EXIT
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/carbonate_failed_points_restart_GPU_v4/run_carbonate_chunked_force_refinement_GPU_v2.py --index "$SLURM_ARRAY_TASK_ID"
