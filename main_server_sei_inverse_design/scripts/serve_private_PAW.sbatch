#!/bin/bash
#SBATCH --job-name=sei_private_PAW_transfer
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/private_PAW_transfer_%j.log
set -euo pipefail
python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/serve_private_DFT_runtime.py \
  --descriptor <MAIN_SERVER_ROOT>/sei_inverse_design/reports/private_PAW_supplement_descriptor.json \
  --report-name private_PAW_server_status.json --ack-name TRANSFER_ACK_V100
