#!/bin/bash
#SBATCH --job-name=sei_recovery_import_probe
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/recovery_import_probe_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate battery_bo
set -euo pipefail
python -c "import numpy,ase,pymatgen.io.vasp; print('BATTERY_BO_IMPORTS_PASSED')"
