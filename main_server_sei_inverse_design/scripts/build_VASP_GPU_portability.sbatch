#!/bin/bash
#SBATCH --job-name=sei_build_V100_P40_VASP
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/build_V100_P40_VASP_%j.log
test -n "${SLURM_JOB_ID:-}" || exit 2
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate battery_bo
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/build_VASP_OpenACC.py \
 --attempt portability_fat_v1 --gpu-targets cc60,cc70,cc89 --report-name VASP_GPU_build_portability_v1.json
