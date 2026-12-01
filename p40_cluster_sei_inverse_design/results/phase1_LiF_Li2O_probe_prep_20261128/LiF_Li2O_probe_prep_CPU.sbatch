#!/bin/bash
#SBATCH --job-name=LiF_Li2O_probe_prep
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/LiF_Li2O_probe_prep_%j.out
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
runtime/p40_CPU_portable_v1_20261105/bin/python3 scripts/prepare_li2o_fraction_probe_v1.py \
  --project . --out-package deployment/periodic_fraction_probe_LiF_Li2O_v1_20261128
