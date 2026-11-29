"""Slurm-only private runtime package. No licensed payload enters local backups."""
from pathlib import Path
import hashlib
import json
import os
import re
import shutil
import subprocess
import tarfile
import time
import xml.etree.ElementTree as ET

ROOT=Path('<HPC_ROOT>/sei_inverse_design')
CORE=re.compile(r'^(?:ld-linux|libc\.|libm\.|libdl\.|libpthread\.|librt\.|libutil\.|libcuda\.|libnvidia)')

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    build=json.loads((ROOT/'reports/VASP_GPU_build_portability_v1.json').read_text())
    work=ROOT/'runtime/portable_VASP_private_v1';work.mkdir(mode=0o700,exist_ok=False)
    status=dict(job_id=os.environ['SLURM_JOB_ID'],stage='collect_runtime_libraries',
        licensed_payload_must_not_enter_local_or_cloud_backup=True)
    def update(**fields):
        status.update(fields);(work/'transfer_status.json').write_text(json.dumps(status,indent=2))
        (ROOT/'reports/portable_VASP_transfer_status.json').write_text(json.dumps(status,indent=2))
    update();package=work/'package';package.mkdir();(package/'bin').mkdir();(package/'lib').mkdir()
    binary=Path(build['binary'])
    if sha(binary)!=build['binary_sha256']:raise ValueError('Portable binary changed')
    shutil.copy2(binary,package/'bin/vasp_std')
    shutil.copy2(binary.parents[2]/'openacc_probe',package/'bin/openacc_probe')
    nv=Path(build['compiler_root']);mpi=nv/'comm_libs/12.4/openmpi4/openmpi-4.1.5'
    for folder in ['bin','lib','share']:
        shutil.copytree(mpi/folder,package/'mpi'/folder,symlinks=False,ignore=shutil.ignore_patterns('*.a','*.la','*.mod','*.h','*.hpp'))
    env=os.environ.copy();env['LD_LIBRARY_PATH']=build['runtime_library_path']
    def dependencies(path):
        result=subprocess.run(['ldd',str(path)],env=env,text=True,capture_output=True)
        if result.returncode:raise RuntimeError('ldd failed for '+str(path))
        for line in result.stdout.splitlines():
            if '=> not found' in line:
                name=line.split()[0]
                if not CORE.match(name):raise RuntimeError('Missing runtime dependency '+name)
            found=re.search(r'=>\s+(/\S+)',line)
            if found:
                source=Path(found.group(1))
                if not CORE.match(source.name):shutil.copy2(source,package/'lib'/source.name)
        return result.stdout
    linkage=dependencies(binary);dependencies(package/'bin/openacc_probe')
    for source in (mpi/'bin/.bin').glob('*'):
        if source.is_file() and source.name in ['mpirun','orterun','orted','ompi_info']:dependencies(source)
    mkl=Path(build['MKL'])/'lib/intel64'
    for pattern in ['libmkl_avx*.so*','libmkl_def.so*','libmkl_mc*.so*','libmkl_vml_avx*.so*','libmkl_vml_def.so*']:
        for source in mkl.glob(pattern):shutil.copy2(source,package/'lib'/source.name)
    for source in (Path(build['CUDA'])/'extras/CUPTI/lib64').glob('libcupti.so*'):
        shutil.copy2(source,package/'lib'/source.name)
    # MPI runtime modules can require non-core OS libraries that are not linked
    # into vasp_std itself. Copy their resolved dependencies, no compiler/source.
    for source in (mpi/'lib/openmpi').glob('*.so'):
        if any(x in source.name for x in ['osc_pt2pt','pml_ob1','btl_vader','btl_self','oob_tcp','plm_rsh','ess_singleton','coll_basic']):dependencies(source)
    (package/'source_build_metadata.json').write_text(json.dumps(build,indent=2))
    (package/'linkage_on_build_host.txt').write_text(linkage)
    # Identical inputs to the approved main-host test, with actual CPU labels.
    approved=json.loads((ROOT/'reports/VASP_GPU_backend_parity.json').read_text())
    if approved.get('accepted') is not True:raise ValueError('Main CPU/GPU reference suite not approved')
    cpu_sources=dict(paper_ENCUT650_bulk=ROOT/'campaigns/bulk_pilot_v1/Li2S/cut650',
        neutral_displaced_elastic=ROOT/'campaigns/bulk_pilot_v1/Li2S/elastic_halfstep',
        charged_vacancy_endpoint=ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1/initial')
    cases=[]
    for name,source in cpu_sources.items():
        dest=package/'parity_inputs'/name;dest.mkdir(parents=True)
        validated=ROOT/'campaigns/GPU_backend_parity_v1/job_194794'/name
        for filename in ['INCAR','POSCAR','POTCAR','KPOINTS']:shutil.copy2(validated/filename,dest/filename)
        payload=(source/'vasprun.xml').read_bytes();last=ET.fromstring(payload).findall('calculation')[-1]
        vector=lambda key:[[float(v) for v in row.text.split()] for row in last.findall("varray[@name='"+key+"']/v")]
        cases.append(dict(case=name,energy_eV=float(last.find("energy/i[@name='e_0_energy']").text),
            forces_eV_A=vector('forces'),stress_VASP_kbar=vector('stress'),source_XML_sha256=hashlib.sha256(payload).hexdigest()))
    (package/'parity_references.json').write_text(json.dumps(cases,indent=2))
    public=dict(binary_sha256=sha(package/'bin/vasp_std'),source_build=build,license_scope='User-authorized private compute hosts only; no public/local/cloud software export',
        libraries_and_inputs={str(p.relative_to(package)):sha(p) for p in package.rglob('*') if p.is_file()},
        GPU_device_parity_required=True,scientific_labels_created=0)
    (package/'manifest.json').write_text(json.dumps(public,indent=2))
    archive=work/'private_runtime.tar.gz'
    update(stage='compress_private_runtime',files=len(public['libraries_and_inputs']))
    with tarfile.open(archive,'w:gz',compresslevel=3) as tar:tar.add(package,arcname='runtime',recursive=True)
    update(stage='ready_for_allocated_transfer',archive=str(archive),archive_bytes=archive.stat().st_size,
        archive_sha256=sha(archive),binary_sha256=public['binary_sha256'])
    while not (work/'TRANSFER_ACK').exists():time.sleep(10)
    update(stage='private_transfer_acknowledged')


if __name__=='__main__':main()
