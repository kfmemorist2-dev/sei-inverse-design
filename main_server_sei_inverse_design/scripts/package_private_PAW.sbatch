#!/bin/bash
#SBATCH --job-name=sei_private_PAW_package
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/private_PAW_package_%j.log
set -euo pipefail
python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/package_private_PAW_supplement.py
