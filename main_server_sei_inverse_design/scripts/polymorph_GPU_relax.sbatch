#!/bin/bash
#SBATCH --job-name=sei_polymorph_GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-1%1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/polymorph_GPU_%A_%a.log
test -n "${SLURM_JOB_ID:-}" || exit 2
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export SEI_BULK_CAMPAIGN=<MAIN_SERVER_ROOT>/sei_inverse_design/campaigns/polymorph_GPU_v1
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
export SEI_STOP_AFTER_RELAX=1
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/run_bulk_pilot.py
