#!/bin/bash
#SBATCH --job-name=sei_failed_oxa_L1_archive
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/failed_oxa_archive_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate battery_bo
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_failed_oxalate_level1_v1.py --source-job "$1" --scheduler-proof "$2" --scheduler-proof-sha256 "$3"
