#!/bin/bash
#SBATCH --job-name=sei_NVHPC_diagnosis
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/NVHPC_diagnosis_%j.log
test -n "${SLURM_JOB_ID:-}" || exit 2
export NVHPC_CUDA_HOME=/usr/local/cuda-11.8
export NVCOMPILER_CUDA_HOME=/usr/local/cuda-11.8
export LD_LIBRARY_PATH=/public/software/hpc_sdk/Linux_x86_64/24.5/compilers/lib:/usr/local/cuda-11.8/lib64:/public/software/gcc-12.2/lib64:${LD_LIBRARY_PATH:-}
/public/software/hpc_sdk/Linux_x86_64/24.5/compilers/bin/nvfortran -V
/public/software/hpc_sdk/Linux_x86_64/24.5/compilers/bin/nvfortran --version
/public/software/hpc_sdk/Linux_x86_64/24.5/comm_libs/mpi/bin/mpif90 --showme:command
