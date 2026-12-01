#!/bin/bash
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
job=periodic_independent_force_validation_v1_20261105
test ! -e "queue/$job"
nohup ./runtime/p40_CPU_portable_v1_20261105/bin/python scripts/queue_GPU_force_validation_UUID_v3.py \
  --project <P40_SERVER_ROOT>/sei_inverse_design --job "$job" --host-kind p40 --gpu 1 \
  --task force-validation --data-package periodic_independent_validation_v1 \
  --additional-model-package fourphase_candidate_v2 > "queue/$job.launch.log" 2>&1 < /dev/null &
echo "$!" > "queue/$job.controller_pid"
