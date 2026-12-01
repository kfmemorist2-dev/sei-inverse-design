#!/bin/bash
#SBATCH --job-name=sei_gamma_refine_archive
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/gamma_refine_archive_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate battery_bo
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_gamma_refined_point_v1.py --array-job "$1" --index "$2" --manifest-sha256 "$3"
