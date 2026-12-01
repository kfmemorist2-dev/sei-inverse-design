#!/bin/bash
#SBATCH --job-name=sei_cu_raw_archive_repair
#SBATCH --partition=node3
#SBATCH --ntasks=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/cu_raw_archive_repair_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_cu_crystal_spin_probe_GPU_v2.py -1 --source-job 196108 --source-array 196089 --source-index 0
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_cu_crystal_spin_probe_GPU_v2.py -1 --source-job 196254 --source-array 196089 --source-index 1
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_cu_crystal_spin_probe_GPU_v2.py -1 --source-job 196255 --source-array 196089 --source-index 2
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_cu_crystal_spin_probe_GPU_v2.py -1 --source-job 196298 --source-array 196089 --source-index 3
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_cu_crystal_spin_probe_GPU_v2.py -1 --source-job 196299 --source-array 196089 --source-index 4
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_cu_crystal_spin_probe_GPU_v2.py -1 --source-job 196300 --source-array 196089 --source-index 5
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_cu_crystal_spin_probe_GPU_v2.py -1 --source-job 196301 --source-array 196089 --source-index 6
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_cu_crystal_spin_probe_GPU_v2.py -1 --source-job 196305 --source-array 196089 --source-index 7
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_cu_crystal_spin_probe_GPU_v2.py -1 --source-job 196308 --source-array 196089 --source-index 8
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_cu_crystal_spin_probe_GPU_v2.py -1 --source-job 196309 --source-array 196089 --source-index 9
python <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_cu_crystal_spin_probe_GPU_v2.py -1 --source-job 196089 --source-array 196089 --source-index 10
