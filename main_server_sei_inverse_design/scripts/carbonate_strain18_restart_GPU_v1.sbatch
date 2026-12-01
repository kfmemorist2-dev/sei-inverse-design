#!/bin/bash
#SBATCH --job-name=sei_carbonate_strain18_restart
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=110G
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/carbonate_strain18_restart_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/carbonate_strain18_restart_v1/run_carbonate_strain18_restart_v1.py --case carbonate_finite_strain_GPU_v1 --index 18
