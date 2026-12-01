#!/bin/bash
#SBATCH --job-name=migr_consolidate_20261127
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/phase1_migration_consolidation_20261127.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/phase1_migration_consolidation_20261127.slurm.err
cd <P40_SERVER_ROOT>/sei_inverse_design
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python3 scripts/consolidate_migration_evidence_v1.py
