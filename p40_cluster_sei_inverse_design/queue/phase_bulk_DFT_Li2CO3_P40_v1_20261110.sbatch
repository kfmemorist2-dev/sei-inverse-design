#!/bin/bash
#SBATCH --job-name=phase_bulk_Li2CO3
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:1
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/phase_bulk_DFT_Li2CO3_P40_v1_20261110/slurm-%j.out
set -euo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
queue=$root/queue/phase_bulk_DFT_Li2CO3_P40_v1_20261110
dep=$root/deployment/phase_bulk_DFT_Li2CO3_P40_v1_20261110
runtime=$root/runtime/periodic_DFT_portable_v1
mkdir -p "$queue" "$dep"
export LD_LIBRARY_PATH=$runtime/lib:$runtime/mpi/lib:/usr/lib/wsl/lib
export OPAL_PREFIX=$runtime/mpi
export OMP_NUM_THREADS=2
export MKL_NUM_THREADS=1
export MKL_THREADING_LAYER=SEQUENTIAL
export CUDA_VISIBLE_DEVICES=0
export CUDA_DEVICE_ORDER=PCI_BUS_ID
printf '{"stage":"submitted","created_utc":"%s"}\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$queue/status.json"
"$root/runtime/p40_CPU_portable_v1_20261105/bin/python" "$root/scripts/prepare_phase_bulk_DFT_v1.py" \
  --project "$root" \
  --out "$dep" \
  --paw-root "$root/runtime/private_PAW_supplement_v1/potpaw_PBE" \
  --phases Li2CO3 > "$queue/preparation.log"
cd "$dep/Li2CO3"
"$runtime/mpi/bin/mpirun" --allow-run-as-root -np 1 --mca plm rsh --mca pml ob1 --mca btl self,vader --mca osc pt2pt --mca coll ^hcoll --bind-to none "$runtime/bin/vasp_std_aux_v2" > vasp.stdout 2> vasp.stderr
printf '{"phase":"Li2CO3","stage":"complete","finished_utc":"%s"}\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$queue/cases.jsonl"
printf '{"stage":"complete","finished_utc":"%s"}\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$queue/status.json"
