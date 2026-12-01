"""Matched fixed-coordinate slab references on the approved periodic GPU backend."""
from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tarfile
import time
import xml.etree.ElementTree as ET

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(Path(__file__).resolve().parent))
from run_bulk_pilot import parse_static,save
from validate_interface_snapshot import electron_charge_from_xml

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES'):raise RuntimeError('Actual Slurm GPU allocation required')
    backend=json.loads((ROOT/'runtime/VASP_GPU_approved.json').read_text())
    binary=Path(backend['binary'])
    if backend.get('accepted') is not True or sha(binary)!=backend['binary_sha256']:raise ValueError('GPU backend approval failed')
    campaign_name=os.environ.get('SEI_STATIC_QUERY_CAMPAIGN','matched_adhesion_v1')
    if campaign_name not in ['matched_adhesion_v1','periodic_neutral_DFT_query_v1']:raise ValueError('Unknown static campaign')
    campaign=ROOT/'campaigns'/campaign_name;manifest=json.loads((campaign/'manifest.json').read_text())
    record=manifest['cases'][int(os.environ['SLURM_ARRAY_TASK_ID'])];source=campaign/record['case']
    if sha(source/'POSCAR')!=record['POSCAR_sha256']:raise ValueError('Matched reference geometry changed')
    out=source/('job_'+os.environ['SLURM_JOB_ID']);out.mkdir(exist_ok=False)
    status=dict(stage='GPU_static_reference_preflight',job_id=os.environ['SLURM_JOB_ID'],record=record,production_MD_admitted=False)
    save(out/'status.json',status)
    try:
        for name in ['POSCAR','INCAR','KPOINTS']:shutil.copy2(source/name,out/name)
        from normalize_VASP_text_inputs import normalize_vasp_text_inputs
        normalize_vasp_text_inputs(out)
        paw={}
        # These are necessary licensed input copies inside the GPU calculation
        # allocation; no PAW bytes leave this server or enter exported archives.
        with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as archive:
            for species in ['Li_sv','S','F']:paw[species]=archive.extractfile(species+'/POTCAR').read()
        original=ROOT/'campaigns/interface_pilot_v1/LiF_Li2S_101_101/POTCAR'
        if b''.join(paw[s] for s in ['Li_sv','S','F'])!=original.read_bytes():raise ValueError('PAW datasets differ from original combined interface')
        (out/'POTCAR').write_bytes(b''.join(paw[s] for s in record['paw_order']))
        save(out/'provenance.json',dict(backend=backend,record=record,
            paw_sha256={s:hashlib.sha256(paw[s]).hexdigest() for s in record['paw_order']},
            input_sha256={name:sha(out/name) for name in ['INCAR','KPOINTS','POSCAR','POTCAR']}))
        env=os.environ.copy();mpi=backend['build']['MPI_root']
        env.update(OPAL_PREFIX=mpi,PATH=mpi+'/bin:'+env['PATH'],LD_LIBRARY_PATH=backend['build']['runtime_library_path'],
            OMP_NUM_THREADS='2',MKL_NUM_THREADS='1',MKL_THREADING_LAYER='SEQUENTIAL',NVCOMPILER_ACC_TIME='1')
        command=[mpi+'/bin/mpirun',*backend['build']['MPI_launcher_arguments'],str(binary)]
        status['stage']='GPU_static_reference_running';save(out/'status.json',status);samples=[]
        with (out/'vasp.stdout').open('w') as stream:
            process=subprocess.Popen(command,cwd=out,env=env,stdout=stream,stderr=subprocess.STDOUT)
            while process.poll() is None:
                r=subprocess.run(['nvidia-smi','--query-gpu=index,memory.used,utilization.gpu','--format=csv,noheader'],capture_output=True,text=True)
                if len(samples)<10000:samples.append(r.stdout)
                time.sleep(10)
        save(out/'GPU_use_samples.json',samples)
        if process.returncode:raise RuntimeError('GPU VASP exited '+str(process.returncode))
        result=parse_static(out);payload=(out/'vasprun.xml').read_bytes()
        actual_charge=electron_charge_from_xml(payload)
        if actual_charge!=0:raise ValueError('Reference electron contract is not neutral')
        last=ET.fromstring(payload).findall('calculation')[-1]
        result['forces_eV_A']=[[float(v) for v in row.text.split()] for row in last.findall("varray[@name='forces']/v")]
        result['stress_convention']='VASP_compressive_positive_GPa'
        result.update(metadata=record,charge_e=actual_charge,XML_sha256=hashlib.sha256(payload).hexdigest(),
            backend_sha256=backend['binary_sha256'],stage='static_reference_complete_requires_matched_analysis',
            training_admitted=False,production_MD_admitted=False)
        if manifest.get('kind')=='periodic_neutral_validation':
            result.update(stage='periodic_neutral_static_complete_requires_independent_model_comparison',
                relaxed_DFT_minimum=False,independent_elastic_tensor=False)
        save(out/'completed.json',result);save(out/'result.json',result)
        status['stage']=result['stage'];save(out/'status.json',status)
    except Exception as exc:status.update(stage='failed',error=str(exc));save(out/'status.json',status);raise


if __name__=='__main__':main()
