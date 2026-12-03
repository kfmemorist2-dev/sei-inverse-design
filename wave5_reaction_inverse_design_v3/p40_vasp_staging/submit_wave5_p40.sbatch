#!/bin/bash
#SBATCH --job-name=wave5_p40
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=24:00:00
#SBATCH --output=/home/aiuser/sei_inverse_design/campaigns/wave5_p40_vasp_v3/slurm_%j.out
#SBATCH --error=/home/aiuser/sei_inverse_design/campaigns/wave5_p40_vasp_v3/slurm_%j.err

set -euo pipefail
cd /home/aiuser/sei_inverse_design/campaigns/wave5_p40_vasp_v3
python3 run_wave5_p40_vasp.py
