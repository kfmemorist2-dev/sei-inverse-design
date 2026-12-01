#!/bin/bash
#SBATCH --job-name=mobj_screen_cav
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/mobj_screen_pilot_caveats_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/mobj_screen_pilot_caveats_20261128.slurm.err
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
export PY=runtime/p40_CPU_portable_v1_20261105/bin/python3
"$PY" scripts/compute_phase1_multiobjective_screening_v1_20261128.py \
  --gaps results/phase1_band_gap_pilot_20261128.json \
  --caveats results/phase1_band_gap_caveats_20261128.json \
  --out results/phase1_multiobjective_screening_pilot_20261128
echo "MOBJ_SCREEN_CAVEATS_DONE"