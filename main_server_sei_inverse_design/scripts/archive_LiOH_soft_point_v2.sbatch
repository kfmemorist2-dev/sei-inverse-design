#!/bin/bash
#SBATCH --job-name=sei_LiOH_soft_archive_v2
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/LiOH_soft_archive_v2_%j.log
set -euo pipefail
/usr/bin/python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_LiOH_soft_point_v2.py "$@"
