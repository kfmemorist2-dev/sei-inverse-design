#!/bin/bash
#SBATCH --job-name=sei_carbonate_NEB_archive
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/phosphate_NEB_terminal_archive_%j.log
set -euo pipefail
/usr/bin/python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_phosphate_NEB_terminal_v3.py "$1"