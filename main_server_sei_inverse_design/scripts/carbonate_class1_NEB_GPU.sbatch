#!/bin/bash
#SBATCH --job-name=sei_carbonate_class1_NEB
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --nice=20
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/carbonate_class1_NEB_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/run_carbonate_class1_NEB_GPU_v1.py --case Li2CO3_class1_VLi_minus1
