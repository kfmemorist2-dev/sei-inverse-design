#!/bin/bash
#SBATCH --job-name=sei_gamma_Li3PO4_charged_capacity_main_GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:2
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=2
#SBATCH --no-requeue
#SBATCH --exclusive
#SBATCH --nodelist=gpu03
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/gamma_Li3PO4_charged_capacity_main_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/gamma_Li3PO4_charged_capacity_dual_KPAR1_GPU_v3/run_gamma_Li3PO4_charged_capacity_dual_KPAR1_GPU_v3.py
