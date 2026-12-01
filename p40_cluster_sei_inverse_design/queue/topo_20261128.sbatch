#!/bin/bash
#SBATCH --job-name=phase1_topo
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:40:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/topo_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/topo_20261128.slurm.err
cd <P40_SERVER_ROOT>/sei_inverse_design
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python3 scripts/compute_phase1_topology_fraction_v1_20261128.py
