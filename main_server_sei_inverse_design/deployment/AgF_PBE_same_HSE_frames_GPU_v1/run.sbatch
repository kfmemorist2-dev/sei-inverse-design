#!/bin/bash
#SBATCH --job-name=sei_AgF_match
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-4%1
#SBATCH --time=06:00:00
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/AgF_same_frames_%A_%a.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
python=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python
printf '%s  %s
' 'bd5f392b5180c8d28361e0c9b6f36bc669e047876f9e9dafd580e98cf4bd1d97' '<MAIN_SERVER_ROOT>/sei_inverse_design/deployment/AgF_PBE_same_HSE_frames_GPU_v1/manifest.json' | sha256sum -c -
rc=0
"$python" <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/AgF_PBE_same_HSE_frames_GPU_v1/run_AgF_PBE_shear_controls_GPU_v1.py || rc=$?
"$python" <MAIN_SERVER_ROOT>/sei_inverse_design/deployment/AgF_PBE_same_HSE_frames_GPU_v1/archive.py "$rc"
exit "$rc"
