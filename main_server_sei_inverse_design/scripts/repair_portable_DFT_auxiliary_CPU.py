"""Recompile auxiliary libraries to AVX2, preserve all GPU objects and old binary."""
from pathlib import Path
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import tarfile

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm repair allocation required')
    build=json.loads((ROOT/'reports/VASP_GPU_build_portability_v1.json').read_text())
    work=ROOT/'runtime/vasp_gpu_nvhpc245_cu124_portability_aux_v2';work.mkdir(mode=0o700,exist_ok=False)
    std=Path(build['binary']).parents[1]/'build/std';nv=Path(build['compiler_root'])
    mpi=nv/'comm_libs/12.4/openmpi4/openmpi-4.1.5'
    env=os.environ.copy();env.update(PATH=str(nv/'compilers/bin')+':'+str(mpi/'bin')+':/public/software/gcc-12.2/bin:'+env['PATH'],
        LD_LIBRARY_PATH=build['runtime_library_path'],NVHPC_CUDA_HOME=build['CUDA'],NVCOMPILER_CUDA_HOME=build['CUDA'],
        NVHPC_COMM_LIBS_HOME=str(nv/'comm_libs/12.4'),OPAL_PREFIX=str(mpi))
    config=(std/'makefile.include').read_text()
    for key,value in [('CC_LIB','nvc -w -tp haswell'),('FC_LIB','nvfortran -tp haswell'),('CXX_PARS','nvc++ -tp haswell --no_warnings')]:
        config=re.sub(r'^'+key+r'\s*=.*$',key+' = '+value,config,flags=re.M)
    (work/'makefile.include.after').write_text(config)
    old_metadata=[]
    with (work/'repair.log').open('w') as log:
        for name in ['lib','parser']:
            folder=std/name;backup=work/('original_'+name);backup.mkdir()
            for path in folder.iterdir():
                if path.is_file() and (path.suffix in ['.o','.a'] or path.name=='makefile.include'):
                    old_metadata.append(dict(path=str(path),sha256=sha(path)))
                    shutil.copy2(path,backup/path.name)
            for path in folder.glob('*.o'):path.unlink()
            for path in folder.glob('*.a'):path.unlink()
            (folder/'makefile.include').write_text(config)
            subprocess.run(['make','-C',str(folder)],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        old_log=Path(build['binary']).parents[2]/'build.log'
        candidates=[line for line in old_log.read_text().splitlines() if line.startswith('mpif90 ') and re.search(r'\s-o\s+vasp(?:\s|$)',line)]
        if len(candidates)!=1:raise ValueError('Cannot identify exact original link command')
        command=shlex.split(candidates[0]);target=work/'bin/vasp_std';target.parent.mkdir()
        command[command.index('-o')+1]=str(target)
        subprocess.run(command,cwd=std,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    repaired=dict(build,binary=str(target),binary_sha256=sha(target),stage='auxiliary_AVX2_repaired_requires_GPU_parity',
        auxiliary_CPU_target='haswell_for_all_C_Cpp_Fortran_auxiliary_code',
        prior_binary_sha256=build['binary_sha256'],diagnosis='V100 timing_C SIGILL on vcvtqq2pd from unpinned CC_LIB target',
        GPU_objects_recompiled=False,original_auxiliary_objects=old_metadata)
    (ROOT/'reports/VASP_GPU_build_portability_aux_v2.json').write_text(json.dumps(repaired,indent=2))
    patch=ROOT/'runtime/portable_VASP_aux_patch_v2';patch.mkdir(mode=0o700,exist_ok=False)
    payload=patch/'payload';(payload/'bin').mkdir(parents=True);(payload/'binary_candidates').mkdir()
    shutil.copy2(target,payload/'bin/vasp_std_aux_v2')
    candidate=dict(binary='bin/vasp_std_aux_v2',binary_sha256=sha(target),source_build_metadata='auxiliary_build_metadata.json',
        actual_GPU_parity_required=True)
    (payload/'binary_candidates/aux_v2.json').write_text(json.dumps(candidate,indent=2))
    (payload/'auxiliary_build_metadata.json').write_text(json.dumps(repaired,indent=2))
    files={str(path.relative_to(payload)):sha(path) for path in payload.rglob('*') if path.is_file()}
    (payload/'patch_manifest.json').write_text(json.dumps(dict(files=files,base_binary_sha256=build['binary_sha256']),indent=2))
    archive=patch/'private_aux_patch_v2.tar.gz'
    with tarfile.open(archive,'w:gz',compresslevel=3) as stream:stream.add(payload,arcname='runtime')
    descriptor=dict(stage='ready_for_allocated_transfer',job_id=os.environ['SLURM_JOB_ID'],archive=str(archive),
        archive_bytes=archive.stat().st_size,archive_sha256=sha(archive),binary_sha256=sha(target))
    (patch/'transfer_status.json').write_text(json.dumps(descriptor,indent=2))
    (ROOT/'reports/portable_VASP_aux_patch_descriptor.json').write_text(json.dumps(descriptor,indent=2))
    print(json.dumps(descriptor))

if __name__=='__main__':main()
