#!/bin/bash
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
job=periodic_binary_tight_Cij_v3_20261105
test ! -e "queue/$job"
nohup ./runtime/p40_CPU_portable_v1_20261105/bin/python scripts/queue_zero_pressure_elastic_physical_v4.py \
  --project <P40_SERVER_ROOT>/sei_inverse_design --job "$job" --host-kind p40 --gpu 1 \
  --model fourphase_candidate --model-package fourphase_candidate_v2 \
  --geometry-package periodic_binary_tight_Cij_v3 > "queue/$job.launch.log" 2>&1 < /dev/null &
echo "$!" > "queue/$job.controller_pid"
