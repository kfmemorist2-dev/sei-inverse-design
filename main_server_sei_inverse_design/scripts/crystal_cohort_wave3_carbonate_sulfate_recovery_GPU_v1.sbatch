#!/bin/bash
#SBATCH --job-name=sei_carbonate_sulfate_recovery
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-1%1
#SBATCH --nodelist=gpu03
#SBATCH --nice=25
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/carbonate_sulfate_recovery_%A_%a.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
archive_on_exit() {
    worker_status=$?
    trap - EXIT
    set +e
    python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_crystal_cohort_wave3_carbonate_sulfate_recovery_GPU_v1.py "$worker_status"
    archive_status=$?
    if [ "$worker_status" -ne 0 ]; then exit "$worker_status"; fi
    exit "$archive_status"
}
trap archive_on_exit EXIT
python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/crystal_cohort_wave3_carbonate_sulfate_recovery_GPU_v1/run_crystal_cohort_level1_GPU_v1.py
