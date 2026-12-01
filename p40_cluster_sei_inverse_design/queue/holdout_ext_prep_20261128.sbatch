#!/bin/bash
#SBATCH --job-name=holdout_ext_prep
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/holdout_ext_prep_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/holdout_ext_prep_20261128.slurm.err
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
export PY=runtime/p40_CPU_portable_v1_20261105/bin/python3
"$PY" "$PY" 2>/dev/null || true
"$PY" scripts/prepare_holdout_dft_labels_ext_v1_20261128.py
echo "HOLDOUT_EXT_PREP_DONE"
