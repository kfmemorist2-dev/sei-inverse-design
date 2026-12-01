#!/bin/bash
set -euo pipefail
cd <V100_SERVER_ROOT>/sei_inverse_design
if [[ "${1:-}" != "run" ]]; then
  test ! -e queue/native_elastic_qualification_V100_v1_20261105
  nohup bash scripts/launch_native_elastic_then_Ag_QA_v1.sh run \
    > queue/native_elastic_then_Ag_QA_v1_20261105.launch.log 2>&1 < /dev/null &
  echo "$!" > queue/native_elastic_then_Ag_QA_v1_20261105.controller_pid
  exit 0
fi
./runtime/v100_portable_v1_20261105/bin/python scripts/queue_dedicated_native_elastic_v1.py \
  --project <V100_SERVER_ROOT>/sei_inverse_design --job native_elastic_qualification_V100_v1_20261105 \
  --package native_GPU_elastic_qualification_v1 --gpu 1 --host-kind v100
./runtime/v100_portable_v1_20261105/bin/python scripts/queue_dedicated_native_elastic_v1.py \
  --project <V100_SERVER_ROOT>/sei_inverse_design --job Ag_native_halfstep_QA_V100_v1_20261105 \
  --package Ag_native_GPU_halfstep_QA_v1 --gpu 1 --host-kind v100
