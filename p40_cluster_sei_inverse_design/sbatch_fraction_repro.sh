#!/bin/bash
#SBATCH --job-name=fraction_repro
#SBATCH --partition=gpu
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/fraction_static_v2_slurmrepro_20261105.sbatch.out
cd <P40_SERVER_ROOT>/sei_inverse_design
exec ./runtime/p40_CPU_portable_v1_20261105/bin/python screen_fraction_geometries.py --project <P40_SERVER_ROOT>/sei_inverse_design --job fraction_static_v2_slurmrepro_20261105 --required-parity ./queue/p40_CPU_portable_v1_20261105/CPU_parity.json
