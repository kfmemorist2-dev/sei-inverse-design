#!/bin/bash
#SBATCH --job-name=sei_LiF_CI_NEB_GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/LiF_NEB_GPU_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/run_charged_NEB_from_pair.py --case LiF_VLi_minus1
