#!/bin/bash
#SBATCH --job-name=vasp_cpu_probe2_20261128
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=00:25:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/vasp_cpu_probe2_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/vasp_cpu_probe2_20261128.slurm.err
set -uo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
work=$root/queue/vasp_cpu_probe2_20261128
runtime=$root/runtime/periodic_DFT_portable_v1
mkdir -p "$work"
rm -rf "$work/case"
cp -r "$root/deployment/Li2O_DFT_elastic_pilot_P40_v1_20261106/strain_0.005_5_+1" "$work/case"
cd "$work/case"
rm -f WAVECAR CHGCAR OUTCAR vasp.stdout vasp.stderr
export LD_LIBRARY_PATH=$runtime/lib:$runtime/mpi/lib
export OPAL_PREFIX=$runtime/mpi
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=8
export MKL_THREADING_LAYER=SEQUENTIAL
start=$(date +%s)
"$runtime/mpi/bin/mpirun" --allow-run-as-root --oversubscribe -np 8 --mca plm rsh --mca pml ob1 --mca btl self,vader --mca osc pt2pt --mca coll ^hcoll --bind-to none "$runtime/bin/vasp_std_aux_v2" > vasp.stdout 2> vasp.stderr
rc=$?
end=$(date +%s)
echo "rc=$rc wall_s=$((end-start))"
echo "== stderr tail =="
tail -4 vasp.stderr
echo "== OUTCAR =="
grep -c "reached required accuracy" OUTCAR
grep "  in kB " OUTCAR | tail -1
