#!/bin/bash
#SBATCH --job-name=sei_oxalate_chunk_archive
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/oxalate_chunk_archive_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate battery_bo
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_oxalate_chunked_Level1_v1.py --source-job "$1" --manifest-sha256 "$2"
