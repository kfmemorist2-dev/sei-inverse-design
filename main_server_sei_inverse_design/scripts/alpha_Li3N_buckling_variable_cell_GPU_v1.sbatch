#!/bin/bash
#SBATCH --job-name=sei_alpha_Li3N_variable_cell
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-1%1
#SBATCH --exclude=gpu04
#SBATCH --nice=11
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/alpha_Li3N_variable_cell_%A_%a.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
archive_on_exit() {
    worker_status=$?
    trap - EXIT
    set +e
    python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_alpha_Li3N_buckling_variable_cell_GPU_v1.py "$worker_status"
    archive_status=$?
    if [ "$worker_status" -ne 0 ]; then exit "$worker_status"; fi
    exit "$archive_status"
}
trap archive_on_exit EXIT
python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/alpha_Li3N_buckling_variable_cell_GPU_v1/run_crystal_cohort_level1_GPU_v1.py
