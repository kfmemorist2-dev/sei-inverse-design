#!/bin/bash
#SBATCH --job-name=sei_polymorph_GPU_LF
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-1%1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/polymorph_GPU_LF_%A_%a.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_BULK_CAMPAIGN=<MAIN_SERVER_ROOT>/sei_inverse_design/campaigns/polymorph_GPU_LF_v2
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
export SEI_STOP_AFTER_RELAX=1
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/run_bulk_pilot.py
