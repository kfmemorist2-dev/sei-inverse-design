#!/bin/bash
#SBATCH --job-name=surface_energy_pilot
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/metal_surface_energy_pilot_P40_v1_20261111.sbatch.out
set -euo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
cd "$root"
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python scripts/summarize_metal_surface_energy_v1.py --project "$root" --job metal_surface_energy_pilot_P40_v1_20261111