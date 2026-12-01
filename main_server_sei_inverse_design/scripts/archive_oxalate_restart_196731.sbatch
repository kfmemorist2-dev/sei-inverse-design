#!/bin/bash
#SBATCH --job-name=sei_oxalate_restart_archive
#SBATCH --partition=node3
#SBATCH --ntasks=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/oxalate_restart_archive_%j.log
set -euo pipefail
/usr/bin/python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_oxalate_closed_restart_v3.py --material oxalate --source-job 196731 --manifest-sha256 34ba83a4560cafc0ef13089fa360b008dfdf872a4a7a7eb635f8e90fe2ffd94e
