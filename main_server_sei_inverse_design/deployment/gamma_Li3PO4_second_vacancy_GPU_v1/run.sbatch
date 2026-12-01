#!/bin/bash
#SBATCH --job-name=sei_gamma_site40
#SBATCH --partition=gpu
#SBATCH --gres=gpu:2
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=2
#SBATCH --no-requeue
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/gamma_second_vacancy_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL=<MAIN_SERVER_ROOT>/sei_inverse_design/runtime/VASP_GPU_approved.json
pkg=<MAIN_SERVER_ROOT>/sei_inverse_design/deployment/gamma_Li3PO4_second_vacancy_GPU_v1
printf '%s  %s
' 'e6a5c6e2c5ac3c29e9380d5d402fdf36fcb2e347720919c5b06eacd6c5a93ba1' "$pkg/manifest.json" | sha256sum -c -
exec <MAIN_SERVER_ROOT>/sei_inverse_design/runtime/chunked_recovery_env_v3/bin/python "$pkg/run_endpoint.py"
