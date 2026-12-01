#!/bin/bash
#SBATCH --job-name=sei_priority_resource_control
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/resource_priority_control_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate battery_bo
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/hold_other_project_GPU_workers.py \
  --capture-job 194849 \
  --archive-sha256 f27d4d80eed93f7c06b238145e2cc8f991e82a3a51846c8492bdca2a3d6f1f92 \
  --verified-backup-checkpoint checkpoint_20261105T115757Z.zip
