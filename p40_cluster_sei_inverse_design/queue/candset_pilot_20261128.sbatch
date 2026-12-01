#!/bin/bash
#SBATCH --job-name=candset_pilot
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/candset_pilot_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/candset_pilot_20261128.slurm.err
set -uo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
export PY=runtime/p40_CPU_portable_v1_20261105/bin/python3
# check-only first
"$PY" scripts/assemble_multiobjective_candidateset_v1_20261128.py \
  --screening results/phase1_multiobjective_screening_prodpath_test_20261128.json \
  --out results/phase1_multiobjective_candidateset_pilot_test_20261128 \
  --check-only
# full pilot assembly
"$PY" scripts/assemble_multiobjective_candidateset_v1_20261128.py \
  --screening results/phase1_multiobjective_screening_prodpath_test_20261128.json \
  --out results/phase1_multiobjective_candidateset_pilot_test_20261128
echo "CANDSET_PILOT_DONE"