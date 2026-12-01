#!/bin/bash
#SBATCH --job-name=sei_transport_ends
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --array=0-3%4
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/transport_ends_%A_%a.log
test -n "${SLURM_JOB_ID:-}" || exit 2
source /public/software/oneapi/setvars.sh > /dev/null 2>&1
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate battery_bo
set -euo pipefail
export LD_LIBRARY_PATH=/public/software/gcc-12.2/lib64:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm:ofi
export I_MPI_HYDRA_BOOTSTRAP=fork
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/run_transport_endpoint.py
