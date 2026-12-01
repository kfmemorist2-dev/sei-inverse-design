#!/bin/bash
#SBATCH --job-name=poly_elastic_pilot
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/poly_elastic_pilot_v1l_20261105.sbatch.out
cd <P40_SERVER_ROOT>/sei_inverse_design
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python poly_elastic_pilot_v1.py
