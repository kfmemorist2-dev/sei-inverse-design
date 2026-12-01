#!/bin/bash
#SBATCH --job-name=fraction_screen_3m_LiF_Li2O
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/fraction_model_screening_three_models_LiF_Li2O_P40_v1_20261128_%j.out
set -euo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
export CUDA_DEVICE_ORDER=PCI_BUS_ID
export CUDA_VISIBLE_DEVICES=0
cd "$root"
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python scripts/screen_fraction_geometries_v2.py \
  --project "$root" \
  --job fraction_model_screening_three_models_LiF_Li2O_P40_v1_20261128 \
  --required-parity "$root/queue/p40_CPU_portable_v1_20261105/CPU_parity.json" \
  --model-packages portable_probe_v1 fourphase_candidate_v2 \
  --probe-package periodic_fraction_probe_LiF_Li2O_v1_20261128
