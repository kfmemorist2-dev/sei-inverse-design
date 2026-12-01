#!/bin/bash
#SBATCH --job-name=phase1_gxc
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/gap_crosscheck_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/gap_crosscheck_20261128.slurm.err
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
export PY=runtime/p40_CPU_portable_v1_20261105/bin/python3
"$PY" scripts/verify_gap_method_v1_20261128.py --out results/phase1_band_gap_crosscheck_20261128
echo "GAP_CROSSCHECK_DONE"
