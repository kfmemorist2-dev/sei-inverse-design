#!/bin/bash
#SBATCH --job-name=sei_Li3N_poly
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-5%1
#SBATCH --time=06:00:00
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/Li3N_polymorph_energy_%A_%a.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python
printf '%s  %s
' '6a9570a81c20b54bd028b0bb61628d1ba9dfaba622a317a0d8f92feaf42ee050' '<MAIN_SERVER_ROOT>/sei_inverse_design/deployment/Li3N_polymorph_energy_GPU_v1/manifest.json' | sha256sum -c -
rc=0
"$python" <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/Li3N_polymorph_energy_GPU_v1/run_AgF_PBE_shear_controls_GPU_v1.py || rc=$?
"$python" <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/Li3N_polymorph_energy_GPU_v1/archive.py "$rc"
exit "$rc"
