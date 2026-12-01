#!/bin/bash
set -euo pipefail
cd <V100_SERVER_ROOT>/sei_inverse_design
job=Li2S_frozen_path_convergence_GPU_v1_20261105
test ! -e "queue/$job"
nohup ./runtime/v100_portable_v1_20261105/bin/python scripts/queue_dedicated_charged_static_v3.py \
  --project <V100_SERVER_ROOT>/sei_inverse_design --job "$job" --host-kind v100 --gpu 1 \
  --package Li2S_frozen_path_convergence_v1 > "queue/$job.launch.log" 2>&1 < /dev/null &
echo "$!" > "queue/$job.controller_pid"
