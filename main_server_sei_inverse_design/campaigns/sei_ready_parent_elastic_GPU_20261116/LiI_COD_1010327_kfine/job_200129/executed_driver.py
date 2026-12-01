"""One qualified native elastic point at an independently audited parent."""
import hashlib,json,os,shutil,tarfile
from pathlib import Path
import numpy as np
from run_bulk_pilot import run
from qualify_main_native_elastic import qualify
from native_elastic_contract import read_native_tensor,require_native_certificate
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    temp=p.with_suffix('.tmp');temp.write_text(json.dumps(v,indent=2,allow_nan=False));temp.replace(p)
def main():
    if not all(os.getenv(k) for k in ('SLURM_JOB_ID','CUDA_VISIBLE_DEVICES','SEI_VASP_GPU_APPROVAL')):raise RuntimeError('Slurm GPU allocation required')
    package=Path(__file__).resolve().parent;cfg=json.loads((package/'manifest.json').read_bytes())
    for name,digest in cfg['files'].items():
        if sha(package/name)!=digest:raise ValueError('Frozen native package differs: '+name)
    entry=cfg['materials'][int(os.environ['SLURM_ARRAY_TASK_ID'])]
    audit=json.loads((package/entry['audit']).read_bytes());spec=entry['point']
    if audit.get('raw_level1_parent_and_controls_audit_passed') is not True:raise ValueError('Audited parent required')
    source=ROOT/entry['source_work'];position=ROOT/audit['actual_relaxed_parent_CONTCAR_member']
    if sha(position)!=audit['actual_relaxed_parent_CONTCAR_sha256'] or sha(source/'final_static/vasprun.xml')!=audit['actual_final_static_XML_sha256']:raise ValueError('Actual source raw geometry/XML changed')
    q=charge_and_result(source/'final_static');material=audit['source_case']
    if q['charge_e']!=0 or q['NELECT']!=material['NELECT'] or len(q['forces_eV_A'])!=material['atoms']:raise ValueError('Source composition/electrons differ')
    if float(np.linalg.norm(q['forces_eV_A'],axis=1).max())>.005 or float(abs(q['stress_VASP_kbar']).max())*.1>.05:raise ValueError('Actual source force/stress gates failed')
    require_same_paw((source/'final_static/vasprun.xml').read_bytes(),audit['actual_PAW_signature'])
    base=ROOT/'campaigns'/package.name/entry['case'];base.mkdir(parents=True,exist_ok=False)
    work=base/('job_'+os.environ['SLURM_JOB_ID']);work.mkdir()
    state=dict(stage='source_and_GPU_preflight',source_case=audit['case'],point=spec,Slurm_job=os.environ['SLURM_JOB_ID'],DFT_property_admitted=False,CPU_scientific_fallback=False)
    save(work/'status.json',state);save(work/'frozen_manifest.json',cfg)
    shutil.copy2(Path(__file__),work/'executed_driver.py');shutil.copy2(package/entry['audit'],work/'source_raw_audit.json')
    try:
        approval=json.loads(Path(os.environ['SEI_VASP_GPU_APPROVAL']).read_bytes())
        if approval.get('accepted') is not True or approval['binary_sha256']!=cfg['required_GPU_binary_sha256']:raise ValueError('Wrong GPU executable')
        pieces=[]
        with tarfile.open(cfg['PAW_archive'],'r:gz') as archive:
            for row in material['PAW_metadata']:
                data=archive.extractfile(row['species']+'/POTCAR').read()
                if hashlib.sha256(data).hexdigest()!=row['sha256']:raise ValueError('Selected PAW bytes differ')
                pieces.append(data)
        potcar=work/'POTCAR';potcar.write_bytes(b''.join(pieces))
        if potcar.read_bytes()!=(source/'POTCAR').read_bytes():raise ValueError('PAW differs from actual parent')
        certificate=qualify(ROOT);require_native_certificate(certificate,cfg['required_GPU_binary_sha256'])
        os.environ['SEI_GPU_ELASTIC_WORKFLOW_APPROVED']=str(certificate)
        shutil.copy2(certificate,work/'native_certificate_snapshot.json')
        leaf=work/spec['label'];leaf.mkdir()
        for name in ('INCAR','KPOINTS'):shutil.copy2(package/entry['folder']/name,leaf/name)
        if sha(package/entry['folder']/'POSCAR')!=sha(position):raise ValueError('Frozen point geometry differs from source')
        save(work/'provenance.json',dict(source_work=entry['source_work'],source_audit_sha256=sha(package/entry['audit']),parent_CONTCAR_sha256=sha(position),source_final_XML_sha256=sha(source/'final_static/vasprun.xml'),native_certificate_sha256=sha(certificate),parent_reoptimized=False))
        state['stage']='actual_GPU_native_point';save(work/'status.json',state)
        values=run(leaf,position,potcar)
        require_normal_gpu_termination((leaf/'OUTCAR').read_bytes(),(leaf/'vasp.stdout').read_bytes())
        require_same_paw((leaf/'vasprun.xml').read_bytes(),audit['actual_PAW_signature'])
        actual=charge_and_result(leaf)
        if actual['charge_e']!=0 or actual['NELECT']!=material['NELECT']:raise ValueError('Actual native point charge differs')
        tensor=read_native_tensor(leaf/'OUTCAR')
        save(work/'result.json',dict(source_case=audit['case'],source_material_id=audit['material_id'],point=spec,quantum=values,Cij_GPa=tensor.tolist(),raw_XML_sha256=sha(leaf/'vasprun.xml'),raw_OUTCAR_sha256=sha(leaf/'OUTCAR'),native_point_only=True,numerical_controls_complete=False,DFT_property_admitted=False,requires_independent_raw_audit=True,full_phonon_stability_verified=False,fracture_toughness=None,ionic_conductivity_S_cm=None,SOC_sensitivity_review_required=audit.get('electronic_scope',{}).get('SOC_sensitivity_review_required',False)))
        state['stage']='native_point_requires_independent_raw_audit';save(work/'status.json',state)
    except Exception as exc:
        state.update(stage='failed_requires_cause_review',error=str(exc));save(work/'status.json',state);raise
if __name__=='__main__':main()
