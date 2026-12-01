#!/bin/bash
#SBATCH --job-name=lmp_e3gnn_smoke
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=16
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/lmp_smoke_%j.out
cd <P40_SERVER_ROOT>/sei_inverse_design
/usr/bin/time -v ./lmp_sevenn -in deployment/polyelastic_pilot_v1/in_lmp_smoke 2>&1 | tail -40
