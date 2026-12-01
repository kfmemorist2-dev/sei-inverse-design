#!/bin/bash
set -euo pipefail
cd <V100_SERVER_ROOT>/sei_inverse_design
job=periodic_neutral_DFT_V100_v1_20261105
test ! -e "queue/$job"
test -e runtime/private_PAW_supplement_v1/manifest.json
test -e deployment/periodic_neutral_DFT_dedicated_v1/source_pending_hold_verified.json
nohup ./runtime/v100_portable_v1_20261105/bin/python scripts/queue_dedicated_periodic_DFT_v4.py \
  --project <V100_SERVER_ROOT>/sei_inverse_design --job "$job" --host-kind v100 --gpu 2 \
  --package periodic_neutral_DFT_dedicated_v1 > "queue/$job.launch.log" 2>&1 < /dev/null &
echo "$!" > "queue/$job.controller_pid"
