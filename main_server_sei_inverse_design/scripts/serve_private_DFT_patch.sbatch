#!/bin/bash
#SBATCH --job-name=sei_private_DFT_aux_patch
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/private_DFT_patch_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate battery_bo
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/serve_private_DFT_runtime.py \
 --descriptor <MAIN_SERVER_ROOT>/sei_inverse_design/reports/portable_VASP_aux_patch_descriptor.json \
 --report-name portable_VASP_aux_server_status.json
