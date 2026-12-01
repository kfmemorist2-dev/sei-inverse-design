#!/bin/bash
#SBATCH --job-name=sei_MPI_diagnostic
#SBATCH --partition=node3
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --output=<MAIN_SERVER_ROOT>/sei_inverse_design/logs/MPI_diagnostic_%j.log
test -n "${SLURM_JOB_ID:-}" || exit 2
source /public/software/oneapi/setvars.sh > /dev/null 2>&1
source /public/software/anaconda3/etc/profile.d/conda.sh
conda activate battery_bo
set -u
export LD_LIBRARY_PATH=/public/software/gcc-12.2/lib64:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm:ofi
export I_MPI_HYDRA_BOOTSTRAP=slurm
hostname
printenv SLURM_NTASKS SLURM_NPROCS SLURM_TASKS_PER_NODE SLURM_JOB_CPUS_PER_NODE SLURM_CPUS_ON_NODE
printf 'FRESH_ALLOCATION_MPI\n'
mpirun -np 2 /bin/hostname
printf 'FRESH_MPI_EXIT=%s\n' "$?"
printf 'SLURM_DIRECT_LAUNCH\n'
srun -n 2 /bin/hostname
printf 'SRUN_EXIT=%s\n' "$?"
printf 'LOCAL_FORK_BOOTSTRAP\n'
I_MPI_HYDRA_BOOTSTRAP=fork mpirun -np 2 /bin/hostname
printf 'FORK_EXIT=%s\n' "$?"
