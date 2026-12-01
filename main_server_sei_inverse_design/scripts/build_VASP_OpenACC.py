"""Compute-node build of licensed VASP source; sources/binary remain on HPC."""
from pathlib import Path
import hashlib
import json
import os
import re
import shutil
import subprocess
import argparse

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
SOURCE=Path('/public/software/somepackages/VASP/vasp.6.4.2')
NV=Path('/public/software/hpc_sdk/Linux_x86_64/24.5')
CUDA=NV/'cuda/12.4'
MPI=NV/'comm_libs/12.4/openmpi4/openmpi-4.1.5'
MKL=Path('/public/software/oneapi/mkl/2022.2.0')

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm build allocation required')
    parser=argparse.ArgumentParser();parser.add_argument('--attempt',default='v3')
    parser.add_argument('--gpu-targets',default='cc89')
    parser.add_argument('--report-name',default='VASP_GPU_build_v1.json')
    args=parser.parse_args()
    if not re.fullmatch(r'cc\d+(,cc\d+)*',args.gpu_targets):raise ValueError('Invalid GPU architectures')
    if Path(args.report_name).name!=args.report_name:raise ValueError('Report must be a filename')
    out=ROOT/'runtime'/('vasp_gpu_nvhpc245_cu124_'+args.attempt)
    out.mkdir(exist_ok=False)
    status=dict(job_id=os.environ['SLURM_JOB_ID'],stage='copy_licensed_source_on_server',
        source=str(SOURCE),compiler_root=str(NV),CUDA=str(CUDA),MKL=str(MKL),
        licensed_source_exported=False,GPU_parity_accepted=False,GPU_compile_targets=args.gpu_targets)
    def update(**fields):
        status.update(fields);(out/'status.json').write_text(json.dumps(status,indent=2))
    update()
    try:
        tree=out/'source'
        shutil.copytree(SOURCE,tree,ignore=shutil.ignore_patterns('build','bin','.git','testsuite'))
        (tree/'bin').mkdir(exist_ok=True)
        env=os.environ.copy()
        env['PATH']=str(NV/'compilers/bin')+':'+str(MPI/'bin')+':'+str(CUDA/'bin')+':/public/software/gcc-12.2/bin:'+env['PATH']
        env.update(NVROOT=str(NV),NVHPC_CUDA_HOME=str(CUDA),NVCOMPILER_CUDA_HOME=str(CUDA),MKLROOT=str(MKL),
            NVHPC_COMM_LIBS_HOME=str(NV/'comm_libs/12.4'),
            OMP_NUM_THREADS='2',MKL_NUM_THREADS='1',MKL_THREADING_LAYER='SEQUENTIAL')
        libraries=[str(CUDA/'lib64'),str(CUDA/'extras/CUPTI/lib64'),str(NV/'math_libs/lib64'),str(NV/'compilers/lib'),str(NV/'compilers/extras/qd/lib'),str(MPI/'lib'),str(MKL/'lib/intel64'),'/public/software/gcc-12.2/lib64']
        env['LD_LIBRARY_PATH']=':'.join(libraries)+':'+env.get('LD_LIBRARY_PATH','')
        compiler=subprocess.check_output([str(NV/'compilers/bin/nvfortran'),'-V'],stderr=subprocess.STDOUT,text=True,env=env)
        wrapper=subprocess.check_output([str(MPI/'bin/mpif90'),'--showme:command'],text=True,env=env)
        (out/'compiler_version.txt').write_text(compiler+'\nMPI wrapper: '+wrapper)
        if 'nvfortran' not in wrapper and 'pgfortran' not in wrapper:raise ValueError('MPI wrapper does not use NVIDIA Fortran')
        original=(SOURCE/'arch/makefile.include.nvhpc_ompi_mkl_omp_acc').read_text()
        gpu_flag='-gpu='+args.gpu_targets+',cuda12.4'
        config=original.replace('-gpu=cc60,cc70,cc80,cuda11.0',gpu_flag)
        config=config.replace('-tp host','-tp haswell')
        config=re.sub(r'^CC_LIB\s*=.*$', 'CC_LIB = nvc -w -tp haswell',config,flags=re.M)
        config=re.sub(r'^FC_LIB\s*=.*$', 'FC_LIB = nvfortran -tp haswell',config,flags=re.M)
        config=re.sub(r'^CXX_PARS\s*=.*$', 'CXX_PARS = nvc++ -tp haswell --no_warnings',config,flags=re.M)
        config=config.replace('-DUSENCCL -DUSENCCLP2P','')
        config=config.replace('-cudalib=cublas,cusolver,cufft,nccl -cuda','-cudalib=cublas,cusolver,cufft -cuda')
        config=re.sub(r'^MKLROOT\s*\?=.*$', 'MKLROOT = '+str(MKL),config,flags=re.M)
        config=re.sub(r'^SCALAPACK_ROOT\s*\?=.*$', '# Separate ScaLAPACK disabled: use the MKL/OpenMPI ABI lane',config,flags=re.M)
        config=re.sub(r'^LLIBS_MKL\s*=\s*-L\$\(SCALAPACK_ROOT\).*$','',config,flags=re.M)
        config=re.sub(r'^LLIBS_MKL\s*=.*$',
            'LLIBS_MKL = -L$(MKLROOT)/lib/intel64 -lmkl_scalapack_lp64 -lmkl_blacs_openmpi_lp64 -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread -lm -ldl',config,flags=re.M)
        (tree/'makefile.include').write_text(config);(out/'makefile.include.audit').write_text(config)
        probe=out/'openacc_probe.f90'
        probe.write_text('program test_gpu\nuse openacc\nimplicit none\ninteger :: i\ninteger :: flags(1024)\nflags=0\n!$acc parallel loop copy(flags)\ndo i=1,1024\n if(acc_on_device(acc_device_nvidia)) flags(i)=1\nenddo\n!$acc end parallel loop\nif(sum(flags)/=1024) stop 7\nprint *, "GPU_KERNEL_EXECUTED",sum(flags)\nend program\n')
        update(stage='compile_OpenACC_probe')
        subprocess.run([str(NV/'compilers/bin/nvfortran'),'-acc',gpu_flag,str(probe),'-o',str(out/'openacc_probe')],env=env,check=True)
        update(stage='compile_VASP_std_OpenACC')
        allocation=subprocess.check_output(['scontrol','show','job',os.environ['SLURM_JOB_ID'],'-o'],text=True)
        cpus=int(re.search(r'(?:^|\s)NumCPUs=(\d+)',allocation).group(1))
        update(allocated_build_cpus=cpus)
        with (out/'build.log').open('w') as log:
            subprocess.run(['make','DEPS=1','-j'+str(cpus),'std'],cwd=tree,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        binary=tree/'bin/vasp_std'
        update(stage='compiled_requires_GPU_kernel_and_DFT_parity',binary=str(binary),
            binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
            template_sha256=hashlib.sha256(original.encode()).hexdigest(),
            makefile_sha256=hashlib.sha256(config.encode()).hexdigest(),runtime_library_path=env['LD_LIBRARY_PATH'])
        (ROOT/'reports'/args.report_name).write_text(json.dumps(status,indent=2))
    except Exception as exc:update(stage='failed',error=str(exc));raise

if __name__=='__main__':main()
