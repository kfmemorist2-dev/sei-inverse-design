"""Native GPU workflow calibration on the actual Slurm node, bound to raw evidence."""
from pathlib import Path
import hashlib
import json
import os
import shutil
import socket
import subprocess
import tarfile
import time
import zipfile
import numpy as np
from native_elastic_contract import read_native_tensor,assess_tensor,native_workflow_from_incar_text,require_native_certificate
from run_bulk_pilot import parse_static
from normalize_VASP_text_inputs import normalize_vasp_text_inputs


def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def qualify(root):
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES'):
        raise RuntimeError('Actual Slurm GPU allocation required')
    approval=json.loads((root/'runtime/VASP_GPU_approved.json').read_text())
    binary=Path(approval['binary'])
    if approval.get('accepted') is not True or sha(binary)!=approval['binary_sha256']:
        raise ValueError('Static GPU approval differs')
    certificate=root/'runtime'/('native_elastic_workflow_approved_'+socket.gethostname()+'_v1.json')
    if certificate.exists():
        require_native_certificate(certificate,approval['binary_sha256']); return certificate
    package=root/'deployment/native_GPU_elastic_qualification_v1'
    config=json.loads((package/'manifest.json').read_text()); record=config['records'][0]
    for name,digest in config['files'].items():
        if sha(package/name)!=digest: raise ValueError('CPU calibration input differs')
    work=root/'campaigns/native_GPU_elastic_main_v1'/('job_'+os.environ['SLURM_JOB_ID'])
    work.mkdir(parents=True,exist_ok=False); folder=work/'Li2S'; folder.mkdir()
    for name in ['INCAR','POSCAR','KPOINTS']: shutil.copy2(package/'Li2S'/name,folder/name)
    normalize_vasp_text_inputs(folder)
    if native_workflow_from_incar_text((folder/'INCAR').read_text())!=config['workflow']:
        raise ValueError('Actual native calibration workflow differs')
    # User-server licensed data remain on the server and never enter raw ZIP.
    paw=root/'campaigns/bulk_pilot_v1/Li2S/POTCAR'
    actual=json.loads((root/'campaigns/bulk_pilot_v1/Li2S/paw_metadata.json').read_text())
    if actual!=config['expected_PAW_metadata']: raise ValueError('Reference PAW metadata differ')
    # Verify the exact private bytes, not only the JSON describing them.
    with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as archive:
        pieces=[archive.extractfile(row['species']+'/POTCAR').read() for row in actual]
    if [hashlib.sha256(v).hexdigest() for v in pieces]!=[r['sha256'] for r in actual] or b''.join(pieces)!=paw.read_bytes():
        raise ValueError('Reference PAW bytes differ')
    shutil.copy2(paw,folder/'POTCAR')
    build=approval['build']; mpi=build['MPI_root']; env=os.environ.copy()
    env.update(OPAL_PREFIX=mpi,PATH=mpi+'/bin:'+env['PATH'],LD_LIBRARY_PATH=build['runtime_library_path'],
        OMP_NUM_THREADS='2',MKL_NUM_THREADS='1',MKL_THREADING_LAYER='SEQUENTIAL',NVCOMPILER_ACC_TIME='0')
    samples=[]; observed=False
    with (folder/'vasp.stdout').open('w') as log:
        process=subprocess.Popen([mpi+'/bin/mpirun',*build['MPI_launcher_arguments'],str(binary)],
            cwd=folder,env=env,stdout=log,stderr=subprocess.STDOUT)
        while process.poll() is None:
            apps=subprocess.run(['nvidia-smi','--query-compute-apps=pid,gpu_uuid,used_gpu_memory','--format=csv,noheader,nounits'],
                capture_output=True,text=True)
            matching=[]
            for line in apps.stdout.splitlines():
                fields=[v.strip() for v in line.split(',')]
                if len(fields)!=3 or not fields[0].isdigit(): continue
                proc=Path('/proc')/fields[0]
                try:
                    if (proc/'cwd').resolve()!=folder.resolve() or (proc/'exe').resolve()!=binary.resolve(): continue
                    gpu=subprocess.check_output(['nvidia-smi','--id='+fields[1],
                        '--query-gpu=uuid,utilization.gpu,memory.used','--format=csv,noheader,nounits'],text=True)
                    values=[v.strip() for v in gpu.split(',')]
                    observed |= float(fields[2])>256 and float(values[1])>0
                    matching.append(dict(pid=int(fields[0]),gpu=gpu))
                except (OSError,ValueError,subprocess.CalledProcessError): continue
            samples.append(dict(matching_actual_binary_processes=matching)); time.sleep(2)
    (work/'GPU_use.json').write_text(json.dumps(samples))
    with zipfile.ZipFile(work/'Li2S_raw.zip','x',zipfile.ZIP_DEFLATED) as z:
        for name in ['INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout']:
            if (folder/name).exists(): z.write(folder/name,name)
    if process.returncode: raise RuntimeError('Native GPU calibration exited '+str(process.returncode))
    parse_static(folder)  # Reject any earlier SCF failure, not merely the last step.
    observed &= 'OpenACC runtime initialized' in (folder/'vasp.stdout').read_text(errors='replace')
    tensor=read_native_tensor(folder/'OUTCAR')
    comparison=assess_tensor(record['reference_Cij_GPa'],tensor,config['native_tensor_relative_limit'],
        config['native_tensor_maximum_absolute_limit_GPa'])
    comparison['accepted']=bool(comparison['accepted'] and observed)
    row=dict(Cij_GPa=tensor.tolist(),native_tensor_comparison=comparison,
        native_quantum_output_dir=str(folder),XML_sha256=sha(folder/'vasprun.xml'),
        native_OUTCAR_sha256=sha(folder/'OUTCAR'),actual_GPU_execution_observed=bool(observed))
    report=work/'result.json'
    report.write_text(json.dumps(dict(results=[row],native_elastic_workflow_accepted=comparison['accepted'],
        package_manifest_sha256=sha(package/'manifest.json')),indent=2))
    if not comparison['accepted']: raise ValueError('Actual-node native GPU workflow qualification failed')
    certificate.write_text(json.dumps(dict(accepted=True,hostname=socket.gethostname(),
        binary_sha256=approval['binary_sha256'],workflow=config['workflow'],
        source_job=os.environ['SLURM_JOB_ID'],calibration_report_file=str(report),
        calibration_report_sha256=sha(report),scope='Host-specific PBE native elastic workflow parity'),indent=2))
    require_native_certificate(certificate,approval['binary_sha256'])
    return certificate
