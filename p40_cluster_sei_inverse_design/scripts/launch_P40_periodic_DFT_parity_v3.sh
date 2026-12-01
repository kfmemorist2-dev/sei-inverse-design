#!/bin/bash
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
job=P40_periodic_DFT_parity_aux_v3_20261105
test ! -e "queue/$job"
test -e runtime/periodic_DFT_portable_v1/binary_candidates/aux_v2.json
nohup ./runtime/p40_CPU_portable_v1_20261105/bin/python scripts/queue_dedicated_DFT_parity_UUID_v3.py \
  --project <P40_SERVER_ROOT>/sei_inverse_design --job "$job" --host-kind p40 --gpu 1 \
  --binary-candidate aux_v2 > "queue/$job.launch.log" 2>&1 < /dev/null &
echo "$!" > "queue/$job.controller_pid"
