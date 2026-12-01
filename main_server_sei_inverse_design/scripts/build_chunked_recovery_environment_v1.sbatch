#!/bin/bash
#SBATCH --job-name=sei_recovery_env_build
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/recovery_env_build_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
ENVROOT=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v1
if test -e "$ENVROOT"; then exit 19; fi
python -m venv --system-site-packages "$ENVROOT"
"$ENVROOT/bin/python" -m pip install 'numpy<2' 'pymatgen==2024.5.1'
"$ENVROOT/bin/python" -c "import numpy,ase,pymatgen.io.vasp; from pymatgen.io.vasp import Incar; p='<MAIN_SERVER_ROOT>/sei_inverse_design/deployment/sulfate_Level1_chunked_GPU_v1/template_INCAR'; assert Incar.from_file(p)['NELECT']==144; print('RECOVERY_ENV_IMPORT_AND_FROZEN_INPUT_PASSED')"
"$ENVROOT/bin/python" -m pip freeze > "$ENVROOT/requirements_observed.txt"
