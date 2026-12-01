#!/bin/bash
#SBATCH --job-name=dftlbl_reconcile_v2_20261128
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/dftlbl_reconcile_v2_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/dftlbl_reconcile_v2_20261128.slurm.err
cd <P40_SERVER_ROOT>/sei_inverse_design
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python3 scripts/reconcile_dft_labels_v3_20261128.py
