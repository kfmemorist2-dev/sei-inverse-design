#!/bin/bash
#SBATCH --job-name=sei_carbonate_class2_frozen_checks_GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --no-requeue
#SBATCH --exclusive
#SBATCH --exclude=gpu03,gpu04
#SBATCH --nice=20
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/carbonate_class2_frozen_checks_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/carbonate_class2_frozen_checks_GPU_v1/run_carbonate_class2_frozen_checks_GPU_v1.py
