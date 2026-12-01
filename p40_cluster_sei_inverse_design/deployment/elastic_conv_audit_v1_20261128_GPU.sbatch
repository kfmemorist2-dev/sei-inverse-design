#!/bin/bash
#SBATCH --job-name=elaudit_gpu_20261128
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:2
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/elaudit_gpu_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/elaudit_gpu_20261128.slurm.err
set -uo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
dep=$root/deployment/elastic_conv_audit_v1_20261128
runtime=$root/runtime/periodic_DFT_portable_v1
joblog=$root/queue/elaudit_gpu_20261128.cases.jsonl
: > "$joblog"
export LD_LIBRARY_PATH=$runtime/lib:$runtime/mpi/lib:/usr/lib/wsl/lib
export OPAL_PREFIX=$runtime/mpi
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MKL_THREADING_LAYER=SEQUENTIAL
export CUDA_DEVICE_ORDER=PCI_BUS_ID

run_block () {
  local gpu=$1; shift
  export CUDA_VISIBLE_DEVICES=$gpu
  for block in "$@"; do
    echo "block=$block gpu=$gpu"
    for case in $(find "$block" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort); do
      ( cd "$block/$case" && rm -f WAVECAR CHGCAR && "$runtime/mpi/bin/mpirun" --allow-run-as-root -np 1 --mca plm rsh --mca pml ob1 --mca btl self,vader --mca osc pt2pt --mca coll ^hcoll --bind-to none "$runtime/bin/vasp_std_aux_v2" > vasp.stdout 2> vasp.stderr )
      rc=$?
      done_ok=$(grep -c "General timing and accounting informations" "$block/$case/OUTCAR" 2>/dev/null || echo 0)
      printf '{"case":"%s","rc":%d,"vasp_done":%d,"finished_utc":"%s"}\n' "$case" "$rc" "$done_ok" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$joblog"
    done
  done
}

blocks_even=(); blocks_odd=(); i=0
for p in "$dep"/*/; do
  for m in "$p"/mesh_*/; do
    if [ $(( i % 2 )) -eq 0 ]; then blocks_even+=("$m"); else blocks_odd+=("$m"); fi
    i=$(( i + 1 ))
  done
done
( run_block 0 "${blocks_even[@]}" ) &
( run_block 1 "${blocks_odd[@]}" ) &
wait
./runtime/p40_CPU_portable_v1_20261105/bin/python3 scripts/analyze_elastic_conv_audit_v1_20261128.py \
  --deployment "$dep" --out results/phase1_elastic_conv_audit_20261128 \
  --pilot-json results/phase1_elastic_corrected_20261128/elastic_corrected_20261128.json --magnitude 0.01
echo "ALL_GPU_RUNS_DONE rc=$?"