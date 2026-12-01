#!/bin/bash
#SBATCH --job-name=sei_LiCl_native_L2_GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/LiCl_native_L2_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/LiCl_Level2_native_GPU_v1/run_Level1_parent_native_elastic_GPU_v1.py
