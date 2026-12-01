#!/bin/bash
#SBATCH --job-name=periodic_fraction_repro_20261107
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/periodic_fraction_static_slurmrepro_20261107.sbatch.out
set -euo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
export CUDA_DEVICE_ORDER=PCI_BUS_ID
export CUDA_VISIBLE_DEVICES=1
cd "$root"
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python scripts/screen_fraction_geometries.py --project "$root" --job periodic_fraction_static_slurmrepro_20261107 --required-parity "$root/queue/p40_CPU_portable_v1_20261105/CPU_parity.json" --probe-package periodic_fraction_probe_v1
