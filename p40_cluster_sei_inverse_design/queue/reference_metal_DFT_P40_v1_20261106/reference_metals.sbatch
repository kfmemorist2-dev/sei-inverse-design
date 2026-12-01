#!/bin/bash
#SBATCH --job-name=ref_metals
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/reference_metal_DFT_P40_v1_20261106/slurm-%j.out
set -euo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
dep=$root/deployment/reference_metal_DFT_P40_v1_20261106
queue=$root/queue/reference_metal_DFT_P40_v1_20261106
mkdir -p "$queue"
runtime=$root/runtime/periodic_DFT_portable_v1
export LD_LIBRARY_PATH=$runtime/lib:$runtime/mpi/lib:/usr/lib/wsl/lib
export OPAL_PREFIX=$runtime/mpi
export OMP_NUM_THREADS=2
export MKL_NUM_THREADS=1
export MKL_THREADING_LAYER=SEQUENTIAL
export CUDA_VISIBLE_DEVICES=1
export CUDA_DEVICE_ORDER=PCI_BUS_ID
export NVCOMPILER_ACC_TIME=0
printf '{"stage":"submitted","created_utc":"%s"}\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$queue/status.json"
run_case() {
  local case=$1
  local work=$dep/$case
  local log=$queue/$case.nvidia-smi.log
  : > "$log"
  (
    while true; do
      nvidia-smi --id=1 --query-gpu=uuid,memory.used,utilization.gpu,temperature.gpu --format=csv,noheader >> "$log"
      sleep 10
    done
  ) &
  local monitor=$!
  set +e
  (
    cd "$work"
    "$runtime/mpi/bin/mpirun" -np 1 --mca plm rsh --mca pml ob1 --mca btl self,vader --mca osc pt2pt --mca coll ^hcoll --bind-to none "$runtime/bin/vasp_std_aux_v2" > vasp.stdout 2> vasp.stderr
  )
  local rc=$?
  set -e
  kill "$monitor" 2>/dev/null || true
  wait "$monitor" 2>/dev/null || true
  if [ "$rc" -ne 0 ]; then
    printf '{"stage":"failed","case":"%s","returncode":%s,"finished_utc":"%s"}\n' "$case" "$rc" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$queue/$case.status.json"
    exit "$rc"
  fi
  printf '{"stage":"complete","case":"%s","finished_utc":"%s"}\n' "$case" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$queue/$case.status.json"
}
run_case Li_bcc
run_case Ag_fcc
printf '{"stage":"complete","finished_utc":"%s"}\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$queue/status.json"