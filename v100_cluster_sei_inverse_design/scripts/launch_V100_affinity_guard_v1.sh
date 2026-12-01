#!/bin/bash
set -euo pipefail
cd <V100_SERVER_ROOT>/sei_inverse_design
nohup /usr/bin/python3 scripts/repair_V100_DFT_CPU_affinity.py --monitor \
  > queue/V100_DFT_affinity_guard_20261105.launch.log 2>&1 < /dev/null &
echo "$!" > queue/V100_DFT_affinity_guard_20261105.controller_pid
