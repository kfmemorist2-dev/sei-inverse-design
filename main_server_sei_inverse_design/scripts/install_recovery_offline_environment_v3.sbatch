#!/bin/bash
#SBATCH --job-name=sei_offline_env_v3
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/offline_env_v3_%j.log
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate sevennet
set -euo pipefail
ROOT=<MAIN_SERVER_ROOT>/sei_inverse_design
BUNDLE=$ROOT/runtime/recovery_offline_py39_v1.zip
while ! test -e "$BUNDLE.ready"; do sleep 5; done
python -m venv "$ROOT/runtime/chunked_recovery_env_v3"
python -c "import hashlib,zipfile; p='$BUNDLE'; assert hashlib.sha256(open(p,'rb').read()).hexdigest()=='019377acaa88c4c12655ec2df181e34d2b770600644d62e6c87ecf1b7d58588c'; zipfile.ZipFile(p).extractall('$ROOT/runtime/recovery_offline_wheels_v1')"
python -c "import json,hashlib,shutil,pathlib; d=pathlib.Path('$ROOT/runtime/recovery_py39_supplement_v1'); m=json.loads((d/'sha256.json').read_text()); assert all(hashlib.sha256((d/n).read_bytes()).hexdigest()==h for n,h in m.items()); [shutil.copy2(d/n,'$ROOT/runtime/recovery_offline_wheels_v1/'+n) for n in m]"
"$ROOT/runtime/chunked_recovery_env_v3/bin/python" -m pip install --no-index --find-links "$ROOT/runtime/recovery_offline_wheels_v1" numpy==1.26.4 scipy==1.13.1 pymatgen==2024.5.1 ase==3.26.0
"$ROOT/runtime/chunked_recovery_env_v3/bin/python" -c "import numpy,ase; from pymatgen.io.vasp import Incar; r='$ROOT/deployment/'; assert Incar.from_file(r+'sulfate_Level1_chunked_GPU_v1/template_INCAR')['NELECT']==144; assert Incar.from_file(r+'oxalate_Level1_chunked_GPU_v1/template_INCAR')['NELECT']==76; print('OFFLINE_ENV_BOTH_FROZEN_INPUTS_PASSED')"
"$ROOT/runtime/chunked_recovery_env_v3/bin/python" -m pip freeze > "$ROOT/runtime/chunked_recovery_env_v3/requirements_observed.txt"
