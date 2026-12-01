#!/bin/bash
#SBATCH --job-name=evmat_s45_verify
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/evmat_s45_verify_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/evmat_s45_verify_20261128.slurm.err
set -uo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
export PY=runtime/p40_CPU_portable_v1_20261105/bin/python3
"$PY" queue/verify_s45_v1_20261128.py
echo "S45_VERIFY_DONE"