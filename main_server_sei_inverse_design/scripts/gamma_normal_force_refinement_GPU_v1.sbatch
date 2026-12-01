#!/bin/bash
#SBATCH --job-name=sei_gamma_normal_force_GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-5,12-17%1
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/gamma_normal_force_%A_%a.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/gamma_normal_force_refinement_GPU_v1/run_gamma_normal_force_refinement_GPU_v1.py --case gamma_normal_force_refinement_GPU_v1 --index "$SLURM_ARRAY_TASK_ID"
