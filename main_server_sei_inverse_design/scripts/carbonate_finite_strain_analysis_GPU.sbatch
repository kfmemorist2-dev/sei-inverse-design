#!/bin/bash
#SBATCH --job-name=sei_carbonate_strain_audit
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/carbonate_strain_audit_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/analyze_main_finite_strain_GPU_v3.py --case carbonate_finite_strain_GPU_v1
