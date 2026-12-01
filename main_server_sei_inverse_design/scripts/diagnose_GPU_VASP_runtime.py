from pathlib import Path
import json
import os
import shutil
import subprocess

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def main():
    if not os.getenv('CUDA_VISIBLE_DEVICES') or not os.getenv('SLURM_JOB_ID'):raise RuntimeError('GPU allocation required')
    out=ROOT/'reports'/('GPU_runtime_diagnostic_'+os.environ['SLURM_JOB_ID']);out.mkdir(exist_ok=False)
    build=json.loads((ROOT/'reports/VASP_GPU_build_v1.json').read_text());nv=Path(build['compiler_root'])
    mpi=nv/'comm_libs/12.4/openmpi4/openmpi-4.1.5'
    env=os.environ.copy();env.update(OPAL_PREFIX=str(mpi),
        PATH=str(nv/'compilers/bin')+':'+str(mpi/'bin')+':/public/software/gcc-12.2/bin:'+env['PATH'],
        LD_LIBRARY_PATH=str(nv/'compilers/extras/qd/lib')+':'+build['runtime_library_path'],
        NVHPC_CUDA_HOME=build['CUDA'],NVCOMPILER_CUDA_HOME=build['CUDA'],NVHPC_COMM_LIBS_HOME=str(nv/'comm_libs/12.4'),
        OMP_NUM_THREADS='2',MKL_NUM_THREADS='1',MKL_THREADING_LAYER='SEQUENTIAL')
    def call(name,cmd,limit=60):
        with (out/(name+'.txt')).open('w') as stream:
            try:r=subprocess.run(cmd,env=env,cwd=out,stdout=stream,stderr=subprocess.STDOUT,timeout=limit);return r.returncode
            except subprocess.TimeoutExpired:return -999
    results={}
    results['ldd']=call('ldd',['ldd',build['binary']])
    probe=out/'MPI_GPU_probe.f90'
    probe.write_text('program probe\nuse mpi\nuse openacc\nimplicit none\ninteger :: ierr,rank,i\ninteger :: flags(1024)\ncall MPI_Init(ierr)\ncall MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)\nprint *, "MPI_STARTED",rank\nflags=0\n!$acc parallel loop copy(flags)\ndo i=1,1024\nif(acc_on_device(acc_device_nvidia)) flags(i)=1\nenddo\n!$acc end parallel loop\nprint *, "MPI_GPU_KERNEL",sum(flags)\nif(sum(flags)/=1024) stop 7\ncall MPI_Finalize(ierr)\nend program\n')
    results['compile_probe']=call('compile_probe',[str(mpi/'bin/mpif90'),'-acc','-gpu=cc89,cuda12.4',str(probe),'-o',str(out/'MPI_GPU_probe')])
    launcher=[str(mpi/'bin/mpirun'),'-np','1','--mca','plm','rsh','--mca','pml','ob1','--mca','btl','self,vader']
    results['MPI_GPU_probe']=call('MPI_GPU_probe',launcher+[str(out/'MPI_GPU_probe')])
    for key in ['INCAR','KPOINTS','POSCAR','POTCAR']:
        shutil.copy2(ROOT/'campaigns/GPU_backend_parity_v1/job_194792/paper_ENCUT650_bulk'/key,out/key)
    if shutil.which('gdb'):
        results['VASP_backtrace']=call('VASP_backtrace',launcher+['gdb','-batch','-ex','run','-ex','bt','--args',build['binary']],120)
    (out/'status.json').write_text(json.dumps(results,indent=2))
    print(json.dumps(results))

if __name__=='__main__':main()
