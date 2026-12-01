#!/bin/bash
#SBATCH --job-name=sei_closed_L1_stages
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/closed_L1_stages_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate battery_bo
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_closed_level1_GPU_case_v1.py --case "$1" --source-job "$2" --closed-stages-only
