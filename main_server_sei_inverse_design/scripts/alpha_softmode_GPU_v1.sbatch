#!/bin/bash
#SBATCH --job-name=sei_alpha_softmode
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-4%1
#SBATCH --nice=5
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/alpha_softmode_%A_%a.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/run_alpha_softmode_GPU_v1.py
