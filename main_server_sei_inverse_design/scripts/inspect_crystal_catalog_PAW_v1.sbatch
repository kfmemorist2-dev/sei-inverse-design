#!/bin/bash
#SBATCH --job-name=sei_catalog_PAW_metadata
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/crystal_PAW_metadata_%j.log
set -euo pipefail
python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/inspect_crystal_catalog_PAW_v1.py
