#!/bin/bash
set -euo pipefail
cd <V100_SERVER_ROOT>/sei_inverse_design
job=binary_periodic_shard1_continue_v2_20261105
test ! -e "queue/$job"
nohup ./runtime/v100_portable_v1_20261105/bin/python scripts/queue_zero_pressure_elastic_UUID_v3.py \
  --project <V100_SERVER_ROOT>/sei_inverse_design --job "$job" --host-kind v100 --gpu 2 \
  --model fourphase_candidate --model-package fourphase_candidate_v2 \
  --geometry-package periodic_binary_shard1_continue_v2 > "queue/$job.launch.log" 2>&1 < /dev/null &
echo "$!" > "queue/$job.controller_pid"
