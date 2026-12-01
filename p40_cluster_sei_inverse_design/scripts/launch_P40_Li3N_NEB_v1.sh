#!/bin/bash
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
job=Li3N_basal_NEB_P40_v1_20261105
test ! -e "queue/$job"
nohup ./runtime/p40_CPU_portable_v1_20261105/bin/python scripts/queue_dedicated_Li3N_NEB.py \
  --project <P40_SERVER_ROOT>/sei_inverse_design --job "$job" --gpu 1 \
  > "queue/$job.launch.log" 2>&1 < /dev/null &
echo "$!" > "queue/$job.controller_pid"
