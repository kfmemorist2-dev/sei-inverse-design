#!/bin/bash
#SBATCH --job-name=sei_private_DFT_P40_patch
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/private_P40_patch_%j.log
set -euo pipefail
python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/serve_private_DFT_runtime.py \
  --descriptor <MAIN_SERVER_ROOT>/sei_inverse_design/reports/portable_VASP_aux_patch_descriptor.json \
  --report-name portable_VASP_P40_aux_server_status.json --ack-name TRANSFER_ACK_P40
