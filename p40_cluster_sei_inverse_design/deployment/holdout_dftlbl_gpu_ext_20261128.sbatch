#!/bin/bash
#SBATCH --job-name=holdout_dftlbl_gpu_ext
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:2
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/holdout_dftlbl_gpu_ext_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/holdout_dftlbl_gpu_ext_20261128.slurm.err
set -uo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
dep=$root/deployment/phase1_holdout_dft_labels_prep_ext_20261128
runtime=$root/runtime/periodic_DFT_portable_v1
joblog=$root/queue/holdout_dftlbl_gpu_ext_20261128.cases.jsonl
: > "$joblog"
export LD_LIBRARY_PATH=$runtime/lib:$runtime/mpi/lib:/usr/lib/wsl/lib
export OPAL_PREFIX=$runtime/mpi
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MKL_THREADING_LAYER=SEQUENTIAL
export CUDA_DEVICE_ORDER=PCI_BUS_ID
run_case () {
  local case=$1 gpu=$2
  if [ -f "$dep/$case/OUTCAR" ] && grep -q "General timing and accounting informations" "$dep/$case/OUTCAR"; then
    printf '{"case":"%s","gpu":%d,"rc":0,"vasp_done":1,"finished_utc":"%s","skipped":"already-done"}\n' "$case" "$gpu" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$joblog"
    return 0
  fi
  ( cd "$dep/$case" && rm -f WAVECAR CHGCAR && "$runtime/mpi/bin/mpirun" --allow-run-as-root -np 1 --mca plm rsh --mca pml ob1 --mca btl self,vader --mca osc pt2pt --mca coll ^hcoll --bind-to none "$runtime/bin/vasp_std_aux_v2" > vasp.stdout 2> vasp.stderr )
  local rc=$?
  local done_ok=$(grep -c "General timing and accounting informations" "$dep/$case/OUTCAR" 2>/dev/null || echo 0)
  printf '{"case":"%s","gpu":%d,"rc":%d,"vasp_done":%d,"finished_utc":"%s"}\n' "$case" "$gpu" "$rc" "$done_ok" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$joblog"
}
export CUDA_VISIBLE_DEVICES=0
for c in LiF_070pct_registry0 LiF_070pct_registry1 LiF_070pct_registry2 LiF_080pct_registry0 LiF_080pct_registry1; do
  run_case "$c" 0
done
export CUDA_VISIBLE_DEVICES=1
for c in LiF_080pct_registry2 LiF_090pct_registry0 LiF_090pct_registry1 LiF_090pct_registry2; do
  run_case "$c" 1
done
wait
./runtime/p40_CPU_portable_v1_20261105/bin/python3 scripts/collect_holdout_dft_labels_v1_20261128.py \
  --deployment "$dep" --out results/phase1_holdout_dft_labels_ext_20261128 --log "$joblog"
echo "ALL_HOLDOUT_EXT_DFTLBL_DONE"
