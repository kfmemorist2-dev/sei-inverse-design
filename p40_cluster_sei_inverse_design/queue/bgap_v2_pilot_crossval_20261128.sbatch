#!/bin/bash
#SBATCH --job-name=bgap_v2_xval
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/bgap_v2_pilot_crossval_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/bgap_v2_pilot_crossval_20261128.slurm.err
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
export PY=runtime/p40_CPU_portable_v1_20261105/bin/python3
"$PY" scripts/extract_band_gap_production_v2_20261128.py \
  --layout pilot \
  --out results/phase1_band_gap_v2_pilot_crossval_20261128 \
  --validate-v1 results/phase1_band_gap_pilot_20261128.json
echo "BGAP_V2_XVAL_DONE"