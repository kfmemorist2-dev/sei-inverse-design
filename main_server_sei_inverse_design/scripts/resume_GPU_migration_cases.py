"""New GPU attempts preserve cancelled DFT inputs, charge and audited geometry."""
from pathlib import Path
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

sys.path.insert(0,str(Path(__file__).resolve().parent))
from run_bulk_pilot import parse_static,save
from validate_interface_snapshot import electron_charge_from_xml
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES'):raise RuntimeError('Actual Slurm GPU required')
    approved=json.loads((ROOT/'runtime/VASP_GPU_approved.json').read_text())
    binary=Path(approved['binary'])
    if approved.get('accepted') is not True or sha(binary)!=approved['binary_sha256']:raise ValueError('GPU backend not approved')
    audit=json.loads((ROOT/'reports/GPU_migration_geometry_audit.json').read_text())
    if audit['all_geometry_checks_passed'] is not True:raise ValueError('Migration geometry audit failed')
    checkpoint=ROOT/'migration_checkpoints/job_194779_r1'
    records=json.loads((checkpoint/'manifest.json').read_text())['checkpoints']
    index=int(os.environ['SLURM_ARRAY_TASK_ID']);record=records[index]
    if index>=6:raise ValueError('Only four endpoints and two registry statics belong in this array')
    static=record.get('kind')=='static_registry'
    case=record['case'];label=case if static else case+'_'+record['endpoint']
    out=ROOT/'campaigns/GPU_migration_resume_v1'/label/('job_'+os.environ['SLURM_JOB_ID'])
    out.mkdir(parents=True,exist_ok=False)
    state=dict(stage='preflight',job_id=os.environ['SLURM_JOB_ID'],source_checkpoint=record,
        original_record_index=index,GPU_backend_sha256=approved['binary_sha256'],production_MD_admitted=False)
    save(out/'status.json',state)
    try:
        source=(ROOT/'campaigns/registry_force_DFT_v1'/case if static else
            ROOT/'campaigns/transport_endpoints_v2'/case/record['endpoint'])
        parent=source if static else ROOT/'campaigns/bulk_pilot_v1'/case.split('_')[0]
        restart=checkpoint/label/'restart_POSCAR'
        if not static and sha(restart)!=record['restart_POSCAR_sha256']:raise ValueError('Checkpoint geometry changed')
        if static and restart.read_bytes()!=(source/'POSCAR').read_bytes():raise ValueError('Frozen query geometry changed')
        if sha(parent/'POTCAR')!=sha(source/('static/POTCAR' if static else 'relax/POTCAR')):
            raise ValueError('PAW differs from cancelled attempt')
        for name in ['POSCAR','POTCAR','KPOINTS']:
            original=restart if name=='POSCAR' else parent/name if name=='POTCAR' else source/name
            shutil.copy2(original,out/name)
        text=(source/'INCAR').read_text()
        # One MPI rank/GPU. Scientific XC, ENCUT, charge, k mesh, force and
        # electronic tolerances are left exactly as originally prepared.
        for key in ['NCORE','NPAR','KPAR']:
            text=re.sub(r'^'+key+r'\s*=.*$',key+' = 1',text,flags=re.M)
        (out/'INCAR').write_text(text)
        from normalize_VASP_text_inputs import normalize_vasp_text_inputs
        normalize_vasp_text_inputs(out)
        before={n:sha(out/n) for n in ['POSCAR','POTCAR','INCAR','KPOINTS']}
        save(out/'provenance.json',dict(input_sha256=before,source_folder=str(source),
            restart_POSCAR_sha256=sha(restart),original_INCAR_sha256=sha(source/'INCAR'),
            GPU_backend=approved,scientific_parameters_reused=True,charge_e=0 if static else record['charge_e']))
        env=os.environ.copy();env.update(LD_LIBRARY_PATH=approved['build']['runtime_library_path'],
            OMP_NUM_THREADS='2',MKL_NUM_THREADS='1',MKL_THREADING_LAYER='SEQUENTIAL',NVCOMPILER_ACC_TIME='1',
            OPAL_PREFIX=approved['build']['MPI_root'],PATH=approved['build']['MPI_root']+'/bin:'+os.environ['PATH'])
        state['stage']='GPU_DFT_running';save(out/'status.json',state)
        observations=[]
        with (out/'vasp.stdout').open('w') as stream:
            command=[approved['build']['MPI_root']+'/bin/mpirun',*approved['build']['MPI_launcher_arguments'],str(binary)]
            process=subprocess.Popen(command,cwd=out,env=env,stdout=stream,stderr=subprocess.STDOUT)
            while process.poll() is None:
                sample=subprocess.run(['nvidia-smi','--query-gpu=index,memory.used,utilization.gpu','--format=csv,noheader'],capture_output=True,text=True)
                if len(observations)<10000:observations.append(sample.stdout)
                time.sleep(10)
        save(out/'GPU_use_samples.json',observations)
        if process.returncode:raise RuntimeError('VASP GPU exited '+str(process.returncode))
        result=parse_static(out);payload=(out/'vasprun.xml').read_bytes()
        charge=electron_charge_from_xml(payload)
        expected=0 if static else record['charge_e']
        if charge!=expected:raise ValueError('Actual electron/charge contract differs')
        result.update(charge_e=charge,XML_sha256=hashlib.sha256(payload).hexdigest(),DFT_backend='VASP_6.4.2_OpenACC',
            metadata=record,production_MD_admitted=False,training_admitted=False)
        if static:
            last=ET.fromstring(payload).findall('calculation')[-1]
            result['forces_eV_A']=[[float(v) for v in row.text.split()] for row in last.findall("varray[@name='forces']/v")]
            result['stress_VASP_compressive_GPa']=result.pop('stress_GPa')
            result['stage']='DFT_static_complete_requires_force_validation'
        else:
            result.update(force_converged=result['max_force_eV_A']<=.025,
                vacancy_identity_verified=False,NEB_ready=False,stage='endpoint_complete_requires_final_identity_audit')
        save(out/'completed.json',result);save(out/'result.json',result)
        state['stage']=result['stage'];save(out/'status.json',state)
    except Exception as exc:state.update(stage='failed',error=str(exc));save(out/'status.json',state);raise


if __name__=='__main__':main()
