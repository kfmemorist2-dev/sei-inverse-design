#!/bin/bash
#SBATCH --job-name=sei_closed_chunk_snapshot
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/closed_chunks_archive_%j.log
set -euo pipefail
/usr/bin/python3 <MAIN_SERVER_ROOT>/sei_inverse_design/scripts/archive_closed_recovery_chunks_v1.py
