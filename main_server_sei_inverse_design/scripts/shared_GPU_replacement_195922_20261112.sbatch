#!/bin/bash
#SBATCH --nice=0
#SBATCH --array=0,1,2,3,4,5,6,7,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23%6
#SBATCH --job-name=sei_carbonate_chunked_remaining_GPU
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/sei_carbonate_chunked_remaining_GPU_%A_%a.log
#SBATCH --gres=gpu:1
#SBATCH --no-requeue
set -euo pipefail
archive_on_exit() {
    worker_status=$?
    trap - EXIT
    set +e
    <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_carbonate_chunked_remaining_GPU_v3.py "$worker_status"
    archive_status=$?
    if [ "$worker_status" -ne 0 ]; then exit "$worker_status"; fi
    exit "$archive_status"
}
trap archive_on_exit EXIT
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/carbonate_chunked_force_refinement_GPU_v3/run_carbonate_chunked_force_refinement_GPU_v2.py --index "$SLURM_ARRAY_TASK_ID"
