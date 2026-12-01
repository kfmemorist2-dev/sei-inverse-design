#!/bin/bash
#SBATCH --job-name=elaudit_prep_20261128
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/elaudit_prep_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/elaudit_prep_20261128.slurm.err
cd <P40_SERVER_ROOT>/sei_inverse_design
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python3 scripts/prepare_elastic_conv_audit_v1_20261128.py --out deployment/elastic_conv_audit_v1_20261128 --phases Ag2S AgF Li2O Li2S Li3N Li3PO4 --meshes 7 9 --magnitude 0.01
