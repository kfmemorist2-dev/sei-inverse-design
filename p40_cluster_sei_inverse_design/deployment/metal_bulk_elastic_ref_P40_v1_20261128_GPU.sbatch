#!/bin/bash
#SBATCH --job-name=metal_ref_gpu_20261128
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:2
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/metal_ref_gpu_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/metal_ref_gpu_20261128.slurm.err
set -uo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
dep=$root/deployment/metal_bulk_elastic_ref_v1_20261128
runtime=$root/runtime/periodic_DFT_portable_v1
joblog=$root/queue/metal_ref_gpu_20261128.cases.jsonl
: > "$joblog"
export LD_LIBRARY_PATH=$runtime/lib:$runtime/mpi/lib:/usr/lib/wsl/lib
export OPAL_PREFIX=$runtime/mpi
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MKL_THREADING_LAYER=SEQUENTIAL
export CUDA_DEVICE_ORDER=PCI_BUS_ID

mpi="$runtime/mpi/bin/mpirun --allow-run-as-root -np 1 --mca plm rsh --mca pml ob1 --mca btl self,vader --mca osc pt2pt --mca coll ^hcoll --bind-to none"

run_vasp () {  # run_vasp <dir>
  local d=$1
  ( cd "$d" && rm -f WAVECAR CHGCAR && "$mpi" "$runtime/bin/vasp_std_aux_v2" > vasp.stdout 2> vasp.stderr )
  local rc=$?
  local done_ok=$(grep -c "General timing and accounting informations" "$d/OUTCAR" 2>/dev/null || echo 0)
  printf '{"dir":"%s","rc":%d,"vasp_done":%d,"finished_utc":"%s"}\n' "$d" "$rc" "$done_ok" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$joblog"
  [ "$rc" -eq 0 ] || return $rc
  [ "$done_ok" -ge 1 ] || return 9
}

pipeline () {
  local gpu=$1 metal=$2
  export CUDA_VISIBLE_DEVICES=$gpu
  echo "=== metal=$metal gpu=$gpu relax ==="
  local md=$dep/$metal
  cp -f "$md/INCAR_relax" "$md/INCAR"
  cp -f "$md/KPOINTS_relax" "$md/KPOINTS"
  run_vasp "$md" || { echo "RELAX_FAIL metal=$metal"; return 1; }
  grep -q "reached required accuracy" "$md/OUTCAR" && echo "relax converged OK ($metal)" || echo "WARN: relax did not report reached required accuracy (check $metal)"
  echo "=== metal=$metal gpu=$gpu generate audit ==="
  "$root/runtime/p40_CPU_portable_v1_20261105/bin/python3" "$root/scripts/generate_metal_audit_from_conctar_v1_20261128.py" --metal "$metal" --root "$dep" > "$root/queue/metal_ref_${metal}_gen.log" 2>&1 || { echo "GEN_FAIL metal=$metal"; cat "$root/queue/metal_ref_${metal}_gen.log"; return 1; }
  echo "=== metal=$metal gpu=$gpu audit statics ==="
  for mesh in "$md"/audit/mesh_*/; do
    for case in $(find "$mesh" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort); do
      run_vasp "$mesh/$case" || { echo "AUDIT_FAIL metal=$metal case=$case"; return 1; }
    done
  done
  echo "=== metal=$metal gpu=$gpu analyze ==="
  "$root/runtime/p40_CPU_portable_v1_20261105/bin/python3" "$root/scripts/analyze_cubic_elastic_v1_20261128.py" --metal "$metal" --root "$dep" --out "$root/results/metal_bulk_elastic_ref_20261128" > "$root/queue/metal_ref_${metal}_analyze.log" 2>&1 || { echo "ANALYZE_FAIL metal=$metal"; cat "$root/queue/metal_ref_${metal}_analyze.log"; return 1; }
  echo "=== metal=$metal DONE ==="
}

pipeline 0 Li &
p1=$!
pipeline 1 Ag &
p2=$!
wait $p1; r1=$?
wait $p2; r2=$?
echo "pipeline results: Li=$r1 Ag=$r2"
exit $(( r1 + r2 ))
