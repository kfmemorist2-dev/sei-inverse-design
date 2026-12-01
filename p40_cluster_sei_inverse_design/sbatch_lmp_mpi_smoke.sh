#!/bin/bash
#SBATCH --job-name=lmp_mpi_smoke
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=16
#SBATCH --dependency=afterany:30
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/lmp_mpi_smoke_%j.out
cd <P40_SERVER_ROOT>/sei_inverse_design
export OMP_NUM_THREADS=1
/usr/bin/time -v mpirun --oversubscribe -np 5 ./lmp_sevenn -in deployment/polyelastic_pilot_v1/in_lmp_mpi_smoke 2>&1 | tail -50
