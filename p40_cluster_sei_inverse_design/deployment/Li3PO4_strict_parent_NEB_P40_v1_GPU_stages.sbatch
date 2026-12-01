#!/bin/bash
#SBATCH --job-name=Li3PO4_strict_parent
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=4-00:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/Li3PO4_strict_parent_%j.out
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
export PY=runtime/p40_CPU_portable_v1_20261105/bin/python3
TS=$(date +%Y%m%dT%H%M%SZ)
EJ=Li3PO4_strict_parent_endpoints_v1_${TS}
NJ=Li3PO4_strict_parent_NEB_v1_${TS}
"$PY" scripts/queue_Li2O_strict_parent_generators_v1.py --project . --job "$EJ" --package Li3PO4_strict_parent_NEB_P40_v1 --gpu 0 --host-kind p40
"$PY" scripts/finalize_Li3PO4_endpoints_and_launch_NEB_v1.py --project . --endpoint-job "$EJ" --package Li3PO4_strict_parent_NEB_P40_v1 --neb-job "$NJ" --gpu 0 --ediff 1e-8 --climb-fmax 0.04
