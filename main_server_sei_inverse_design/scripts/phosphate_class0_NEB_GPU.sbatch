#!/bin/bash
#SBATCH --job-name=sei_phosphate_class0_NEB
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --nice=0
#SBATCH --exclusive
#SBATCH --mem=110G
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/phosphate_class0_NEB_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/run_phosphate_class0_NEB_GPU_v1.py --case Li3PO4_class0_VLi_minus1
