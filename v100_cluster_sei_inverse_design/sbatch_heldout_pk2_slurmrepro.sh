#!/bin/bash
#SBATCH --job-name=heldout_pk2_repro
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=2
#SBATCH --output=<V100_SERVER_ROOT>/sei_inverse_design/queue/heldout_elastic_PK2_v2_slurmrepro2_20261105.sbatch.out
cd <V100_SERVER_ROOT>/sei_inverse_design
exec ./runtime/v100_portable_v1_20261105/bin/python queue_heldout_elastic_probe.py --project <V100_SERVER_ROOT>/sei_inverse_design --job heldout_elastic_PK2_v2_slurmrepro2_20261105 --gpu 0 --probe-package heldout_elastic_v2 --stress-measure PK2 --required-parity ./queue/v100_offline_CPU_check_v3_20261105/CPU_parity.json
