#!/bin/bash
#SBATCH --job-name=phase1_evm
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/evm_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/evm_20261128.slurm.err
cd <P40_SERVER_ROOT>/sei_inverse_design
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python3 scripts/compute_phase1_evidence_matrix_v1_20261128.py
