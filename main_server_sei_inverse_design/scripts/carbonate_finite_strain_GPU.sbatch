#!/bin/bash
#SBATCH --job-name=sei_carbonate_finite_strain
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-23%1
#SBATCH --nice=15
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/carbonate_strain_%A_%a.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/run_main_finite_strain_GPU_point_v3.py --case carbonate_finite_strain_GPU_v1 --index "$SLURM_ARRAY_TASK_ID"
