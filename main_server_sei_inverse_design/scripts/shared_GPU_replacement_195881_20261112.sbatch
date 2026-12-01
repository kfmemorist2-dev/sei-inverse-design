#!/bin/bash
#SBATCH --nice=0
#SBATCH --array=3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66%6
#SBATCH --job-name=sei_crystal_L1_GPU_wave4
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/crystal_L1_%A_%a.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
archive_on_exit() {
    worker_status=$?
    trap - EXIT
    set +e
    python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_crystal_cohort_GPU_wave4_v1.py "$worker_status"
    archive_status=$?
    if [ "$worker_status" -ne 0 ]; then exit "$worker_status"; fi
    exit "$archive_status"
}
trap archive_on_exit EXIT
python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/crystal_cohort_level1_GPU_wave4_v1/run_crystal_cohort_level1_GPU_v1.py
