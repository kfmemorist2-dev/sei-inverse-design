#!/bin/bash
#SBATCH --job-name=sei_strict_seed_GPU_QA
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-2%1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/strict_seed_%A_%a.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
phases=(Li2O Li3N Ag2S)
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/continue_bulk_seed_GPU_native_v2.py --phase "${phases[$SLURM_ARRAY_TASK_ID]}"
