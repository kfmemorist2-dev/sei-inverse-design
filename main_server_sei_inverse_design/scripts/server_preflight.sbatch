#!/bin/bash
#SBATCH --job-name=sei_dft_preflight
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/preflight_%j.log
set -o pipefail
test -n "${SLURM_JOB_ID:-}" || exit 2
ROOT=<MAIN_SERVER_ROOT>/sei_inverse_design
mkdir -p "$ROOT/reports"
source /public/software/oneapi/setvars.sh > "$ROOT/reports/oneapi_setup.log" 2>&1
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate battery_bo
set -euo pipefail
export OMP_NUM_THREADS=1
ldd /public/software/somepackages/VASP/vasp.6.4.2/bin/vasp_std > "$ROOT/reports/vasp_ldd.txt"
tar -tzf /public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz > "$ROOT/reports/paw54_members.txt"
command -v mpirun > "$ROOT/reports/mpi_command.txt"
python -m pip show ase pymatgen numpy scipy > "$ROOT/reports/python_packages.txt" 2>&1 || true
printf 'PREFLIGHT_COMPLETE\n'
