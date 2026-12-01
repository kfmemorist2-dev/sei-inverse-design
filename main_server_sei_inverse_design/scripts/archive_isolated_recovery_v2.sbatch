#!/bin/bash
#SBATCH --job-name=sei_isolated_recovery_archive
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/isolated_recovery_archive_%j.log
set -euo pipefail
/usr/bin/python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_isolated_recovery_v2.py --material "$1" --source-job "$2" --manifest-sha256 "$3"
