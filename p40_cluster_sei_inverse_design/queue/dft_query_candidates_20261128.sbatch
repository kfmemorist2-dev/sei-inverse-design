#!/bin/bash
#SBATCH --job-name=dftq_prep_20261128
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=00:30:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/dft_query_candidates_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/dft_query_candidates_20261128.slurm.err
cd <P40_SERVER_ROOT>/sei_inverse_design
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python3 scripts/prepare_dft_query_candidate_report_v1_20261128.py
