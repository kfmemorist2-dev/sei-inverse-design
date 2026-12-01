#!/bin/bash
#SBATCH --job-name=sei_carbonate_pilot_archive
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/carbonate_pilot_archive_%j.log
set -euo pipefail
/usr/bin/python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_carbonate_chunked_pilot_v3.py