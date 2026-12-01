#!/bin/bash
#SBATCH --job-name=poly_907_recheck
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/poly_e3gnn_orig907_gpu1_recheck_20261106/slurm-%j.out
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
export OMP_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=1
D=<P40_SERVER_ROOT>/sei_inverse_design/queue/poly_e3gnn_orig907_gpu1_recheck_20261106
printf '{"stage":"submitted","created_utc":"%s"}\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$D/status.json"
mpirun --oversubscribe -np 1 ./lmp_sevenn -in "$D/in_lmp_smoke10" > "$D/lmp_smoke.out" 2> "$D/time.err"
printf '{"stage":"complete","finished_utc":"%s"}\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$D/status.json"
