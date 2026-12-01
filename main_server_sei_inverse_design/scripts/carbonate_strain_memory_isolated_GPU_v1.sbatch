#!/bin/bash
#SBATCH --job-name=sei_carbonate_strain_isolated
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=20-22%1
#SBATCH --nice=0
#SBATCH --mem=110G
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/carbonate_isolated_strain_%A_%a.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/run_carbonate_strain_memory_isolated_GPU_v1.py --case carbonate_finite_strain_GPU_v1 --index "$SLURM_ARRAY_TASK_ID"
