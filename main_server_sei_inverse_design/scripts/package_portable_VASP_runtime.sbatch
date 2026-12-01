#!/bin/bash
#SBATCH --job-name=sei_package_private_DFT
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/package_private_DFT_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/package_portable_VASP_runtime.py
