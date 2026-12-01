#!/bin/bash
#SBATCH --job-name=li2s_reconsolidate
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/li2s_consolidate_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/li2s_consolidate_20261128.slurm.err
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
export PY=runtime/p40_CPU_portable_v1_20261105/bin/python3
"$PY" scripts/consolidate_li2s_barrier_v1_20261128.py
"$PY" scripts/compute_phase1_evidence_matrix_v1_20261128.py
"$PY" scripts/compute_phase1_multiobjective_screening_v1_20261128.py --out results/phase1_multiobjective_screening_pilot_20261128
echo "LI2S_RECONSOLIDATE_DONE"
