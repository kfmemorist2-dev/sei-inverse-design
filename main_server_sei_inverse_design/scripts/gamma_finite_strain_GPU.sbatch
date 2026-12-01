#!/bin/bash
#SBATCH --job-name=sei_gamma_finite_strain
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-23%1
#SBATCH --nice=30
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/gamma_strain_%A_%a.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/run_gamma_finite_strain_GPU_point_v1.py --index "$SLURM_ARRAY_TASK_ID"
