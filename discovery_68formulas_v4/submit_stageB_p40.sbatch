#!/bin/bash
#SBATCH --job-name=stageB_v4_68
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH --output=/home/aiuser/sei_inverse_design/campaigns/stageB_frontier_68catalog_p40_v4/slurm_%j.out
#SBATCH --error=/home/aiuser/sei_inverse_design/campaigns/stageB_frontier_68catalog_p40_v4/slurm_%j.err
cd /home/aiuser/sei_inverse_design/campaigns/stageB_frontier_68catalog_p40_v4
exec /usr/bin/python3 -u run_stageB_p40_vasp.py
