#!/bin/bash
#SBATCH --job-name=metal_surface_conv_audit
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:1
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/phase1_metal_surface_conv_audit_20261128/slurm-%j.out
set -euo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
queue=$root/queue/phase1_metal_surface_conv_audit_20261128
dep=$root/deployment/phase1_metal_surface_conv_audit_20261128
runtime=$root/runtime/periodic_DFT_portable_v1
mkdir -p "$queue"
test -f "$dep/manifest.json" || { echo "FATAL: prep manifest missing: $dep/manifest.json" >&2; exit 1; }
export LD_LIBRARY_PATH=$runtime/lib:$runtime/mpi/lib:/usr/lib/wsl/lib
export OPAL_PREFIX=$runtime/mpi
export OMP_NUM_THREADS=2
export MKL_NUM_THREADS=1
export MKL_THREADING_LAYER=SEQUENTIAL
export CUDA_DEVICE_ORDER=PCI_BUS_ID
export CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-0}
printf '{"stage":"submitted","created_utc":"%s"}\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$queue/status.json"
echo "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES" | tee "$queue/gpu.log"
nvidia-smi -L | tee -a "$queue/gpu.log"
n=0
for case_dir in "$dep"/*/*; do
  [ -d "$case_dir" ] || continue
  n=$((n+1))
  case=$(basename "$case_dir")
  [ -f "$case_dir/POSCAR" ] && [ -f "$case_dir/INCAR" ] && [ -f "$case_dir/KPOINTS" ] && [ -f "$case_dir/POTCAR" ] || { echo "FATAL: incomplete inputs $case_dir" >&2; exit 1; }
  (
    cd "$case_dir"
    "$runtime/mpi/bin/mpirun" --allow-run-as-root -np 1 --mca plm rsh --mca pml ob1 --mca btl self,vader --mca osc pt2pt --mca coll ^hcoll --bind-to none "$runtime/bin/vasp_std_aux_v2" > vasp.stdout 2> vasp.stderr
  )
  printf '{"case":"%s","stage":"complete","finished_utc":"%s","dir":"%s"}\n' "$case" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$case_dir" >> "$queue/cases.jsonl"
done
printf '{"stage":"complete","ncases":"%d","finished_utc":"%s"}\n' "$n" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$queue/status.json"