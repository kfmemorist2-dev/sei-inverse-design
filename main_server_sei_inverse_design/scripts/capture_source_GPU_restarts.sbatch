#!/bin/bash
#SBATCH --job-name=sei_GPU_restart_capture
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/resource_restart_capture_%j.log
source <MAIN_SERVER_ROOT>/sei_field_programming/reproducibility/05_lammps/environment.sh
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/capture_source_GPU_restarts.py
