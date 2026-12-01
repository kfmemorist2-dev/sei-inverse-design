#!/bin/bash
#SBATCH --job-name=sei_CI_NEB_GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/diffusion_GPU_%j.log
test -n "${SLURM_JOB_ID:-}" || exit 2
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/resume_diffusion_pilot.py \
 --GPU-backend-approved <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json \
 --checkpoint-dir <MAIN_SERVER_ROOT>/sei_inverse_design/migration_checkpoints/job_194779_r1/Li2S_NEB
