#!/bin/bash
#SBATCH --job-name=phase1_gap_caveats
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/gap_caveats_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/gap_caveats_20261128.slurm.err
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
export PY=runtime/p40_CPU_portable_v1_20261105/bin/python3
"$PY" scripts/generate_band_gap_caveats_v1_20261128.py
echo "GAP_CAVEATS_DONE"
