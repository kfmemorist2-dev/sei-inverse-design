#!/bin/bash
#SBATCH --job-name=Li3PO4_221_prep
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/Li3PO4_221_prep_%j.out
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
runtime/p40_CPU_portable_v1_20261105/bin/python3 scripts/prepare_Li3PO4_strict_parent_NEB_v1.py \
  --project . --out-package deployment/Li3PO4_strict_parent_NEB_P40_v1_2x2x1 \
  --supercell 2,2,1 --kmesh 2,2,4
