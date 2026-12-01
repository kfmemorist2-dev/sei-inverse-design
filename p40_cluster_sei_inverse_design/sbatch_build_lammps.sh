#!/bin/bash
#SBATCH --job-name=build_lmp_7n
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=16
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/build_lammps_sevenn_%j.out
bash <P40_SERVER_ROOT>/sei_inverse_design/build_lammps_sevenn.sh
