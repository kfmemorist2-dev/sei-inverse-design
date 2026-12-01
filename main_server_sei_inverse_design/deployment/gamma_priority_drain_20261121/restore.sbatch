#!/bin/bash
#SBATCH --job-name=sei_restore_gamma
#SBATCH --partition=node1,node2,node3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:05:00
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/sei_restore_gamma_%j.log
set -euo pipefail
cd <MAIN_SERVER_ROOT>/sei_inverse_design
printf '%s  %s\n' '74f9d4de18c4b3286261a9abbb5f9fa9d5a24a7c201f5ca335c1ee047b44085f' 'deployment/gamma_priority_drain_20261121/full_tasks.json' 'f17b65c8e46bdcb021516bee316dcf1b07f4a4f55ce5a4d558093e95a5ac7d78' 'deployment/sei_continuous_GPU_20261116/tasks.json' | sha256sum -c -
tmp="deployment/sei_continuous_GPU_20261116/tasks.json.restore.${SLURM_JOB_ID}"
cp deployment/gamma_priority_drain_20261121/full_tasks.json "$tmp"
mv "$tmp" deployment/sei_continuous_GPU_20261116/tasks.json
sha256sum deployment/sei_continuous_GPU_20261116/tasks.json
