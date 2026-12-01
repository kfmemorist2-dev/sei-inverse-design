#!/bin/bash
#SBATCH --job-name=poly_1gpu_omp1
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:1
#SBATCH --mem=24G
#SBATCH --time=00:45:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/poly_e3gnn_single_40A_gpu1_omp1_v1_20261106/slurm-%j.out
set -euo pipefail
cd <P40_SERVER_ROOT>/sei_inverse_design
export OMP_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
D=<P40_SERVER_ROOT>/sei_inverse_design/queue/poly_e3gnn_single_40A_gpu1_omp1_v1_20261106
printf '{"stage":"submitted","created_utc":"%s"}\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$D/status.json"
/usr/bin/time -v mpirun --oversubscribe -np 1 ./lmp_sevenn -in "$D/in_lmp_single_smoke_40A" > "$D/lmp_smoke.out" 2> "$D/time.err"
printf '{"stage":"complete","finished_utc":"%s"}\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$D/status.json"
