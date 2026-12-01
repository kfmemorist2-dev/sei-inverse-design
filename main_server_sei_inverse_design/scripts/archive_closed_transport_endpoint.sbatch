#!/bin/bash
#SBATCH --job-name=sei_closed_endpoint_archive
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/endpoint_archive_%j.log
set -euo pipefail
python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_closed_transport_endpoint.py "$@"
