#!/bin/bash
#SBATCH --job-name=sei_phosphate_controls_archive
#SBATCH --partition=node3
#SBATCH --ntasks=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/phosphate_controls_archive_%j.log
set -euo pipefail
/usr/bin/python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_phosphate_class0_frozen_checks_v1.py 196735
