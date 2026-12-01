#!/bin/bash
#SBATCH --job-name=sei_contact_energy_audit
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/contact_witness_v3_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/analyze_Li_contact_v3.py
