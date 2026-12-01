#!/bin/bash
#SBATCH --job-name=interface_validation_v3_20261107_attempt3_gpu0
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/interface_validation_v3_20261107_attempt3_gpu0.sbatch.out
set -euo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
export CUDA_DEVICE_ORDER=PCI_BUS_ID
export CUDA_VISIBLE_DEVICES=0
cd "$root"
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python scripts/queue_GPU_force_validation_UUID_v3.py --project "$root" --job interface_validation_v3_20261107_attempt3_gpu0 --host-kind p40 --gpu 0 --task interface-validation --data-package interface_full_validation_v2 --model-package portable_probe_v1 --additional-model-package fourphase_candidate_v2
