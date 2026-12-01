#!/bin/bash
#SBATCH --job-name=sei_AgF_geom
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-2%1
#SBATCH --time=06:00:00
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/AgF_parent_shear_%A_%a.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python
printf '%s  %s
' '67fafb25f2dd272cd15bf7a6c03d2b66f21387f8089d9e22f699030f4aa89db5' '<MAIN_SERVER_ROOT>/sei_inverse_design/deployment/AgF_PBE_on_HSE_parent_shear_GPU_v1/manifest.json' | sha256sum -c -
rc=0
"$python" <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/AgF_PBE_on_HSE_parent_shear_GPU_v1/run_AgF_PBE_shear_controls_GPU_v1.py || rc=$?
"$python" <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/AgF_PBE_on_HSE_parent_shear_GPU_v1/archive.py "$rc"
exit "$rc"
