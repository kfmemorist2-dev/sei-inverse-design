#!/bin/bash
#SBATCH --job-name=sei_beta_Li3N_class0_NEB
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --exclude=gpu04
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --nice=12
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/beta_Li3N_class0_NEB_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/beta_Li3N_class0_NEB_GPU_v1/run.py --case beta_Li3N_ideal_class0_VLi_minus1
