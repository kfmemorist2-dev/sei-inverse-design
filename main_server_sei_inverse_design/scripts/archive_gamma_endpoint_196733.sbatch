#!/bin/bash
#SBATCH --job-name=sei_gamma_endpoint_archive
#SBATCH --partition=node3
#SBATCH --ntasks=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/gamma_endpoint_archive_%j.log
set -euo pipefail
/usr/bin/python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_gamma_endpoint_relax_v1.py 196733
