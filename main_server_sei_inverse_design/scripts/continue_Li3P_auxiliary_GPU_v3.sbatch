#!/bin/bash
#SBATCH --job-name=sei_Li3P_aux_continue
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --nice=5
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/Li3P_aux_continue_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/continue_Li3P_auxiliary_GPU_v3.py
