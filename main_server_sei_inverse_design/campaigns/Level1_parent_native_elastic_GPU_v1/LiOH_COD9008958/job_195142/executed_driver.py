"""Native GPU elasticity at the audited LiOH Level1 parent; no parent rerun."""
from pathlib import Path
import hashlib,json,os,shutil,socket,tarfile
import numpy as np
from run_bulk_pilot import run
from qualify_main_native_elastic import qualify
from native_elastic_contract import read_native_tensor,assess_tensor,require_native_certificate
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from sei import vrh
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(path,obj):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(obj,indent=2,allow_nan=False));tmp.replace(path)


def main():
    if not all(os.getenv(k) for k in ['SLURM_JOB_ID','CUDA_VISIBLE_DEVICES','SEI_VASP_GPU_APPROVAL']):raise RuntimeError('Actual Slurm GPU allocation and approval required')
    package=Path(__file__).resolve().parent;config=json.loads((package/'manifest.json').read_text());meta=config['metadata']
    for name,digest in config['files'].items():
        if sha(package/name)!=digest:raise ValueError('Frozen native input/helper differs')
    if meta['case']!='LiOH_COD9008958' or meta['phase']!='LiOH' or meta['atoms']!=6 or meta['NELECT']!=20:raise ValueError('This frozen pilot only admits the audited neutral LiOH parent')
    source=ROOT/meta['source_work'];audit=json.loads((package/'source_Level1_raw_audit.json').read_text())
    state_source=json.loads((source/'status.json').read_text());result_source=json.loads((source/'result.json').read_text())
    if not audit['raw_level1_parent_and_controls_audit_passed'] or state_source['stage']!='closed_parent_requires_independent_raw_audit' or not result_source['provisional_parent_and_controls_passed']:raise ValueError('Accepted closed source Level1 parent required')
    if sha(source/'relax2/CONTCAR')!=meta['parent_CONTCAR_sha256'] or sha(source/'relax2/vasprun.xml')!=meta['parent_relaxation_XML_sha256'] or sha(source/'final_static/vasprun.xml')!=meta['source_final_static_XML_sha256']:raise ValueError('Actual original parent changed')
    approval=json.loads(Path(os.environ['SEI_VASP_GPU_APPROVAL']).read_text())
    if not approval['accepted'] or approval['binary_sha256']!=config['required_GPU_binary_sha256']:raise ValueError('Wrong GPU approval')
    base=ROOT/'campaigns/Level1_parent_native_elastic_GPU_v1'/meta['case'];base.mkdir(parents=True,exist_ok=False)
    work=base/('job_'+os.environ['SLURM_JOB_ID']);work.mkdir();state=dict(stage='private_PAW_and_parent_preflight',source=meta,package_manifest_sha256=sha(package/'manifest.json'),Slurm_job=os.environ['SLURM_JOB_ID'],hostname=socket.gethostname(),CPU_scientific_fallback=False,production_transport_admitted=False)
    save(work/'status.json',state);save(work/'frozen_manifest.json',config);shutil.copy2(Path(__file__),work/'executed_driver.py')
    try:
        blocks=[]
        with tarfile.open(config['PAW_archive'],'r:gz') as archive:
            for row in config['PAW_metadata']:
                member=archive.extractfile(row['species']+'/POTCAR')
                if member is None:raise ValueError('Selected PAW component absent')
                data=member.read()
                if hashlib.sha256(data).hexdigest()!=row['sha256']:raise ValueError('Actual PAW component differs')
                blocks.append(data)
        potcar=work/'POTCAR';potcar.write_bytes(b''.join(blocks))
        if potcar.read_bytes()!=(source/'POTCAR').read_bytes():raise ValueError('Elastic PAW differs from actual Level1 parent')
        position=source/'relax2/CONTCAR';q=charge_and_result(source/'final_static')
        if q['charge_e']!=0 or q['NELECT']!=meta['NELECT'] or float(np.linalg.norm(q['forces_eV_A'],axis=1).max())>.005 or float(abs(q['stress_VASP_kbar']).max())*.1>.05:raise ValueError('Actual source parent gates no longer pass')
        signature=audit['actual_PAW_signature'];require_same_paw((source/'final_static/vasprun.xml').read_bytes(),signature)
        certificate=qualify(ROOT);os.environ['SEI_GPU_ELASTIC_WORKFLOW_APPROVED']=str(certificate)
        require_native_certificate(certificate,config['required_GPU_binary_sha256'])
        shutil.copy2(certificate,work/'native_certificate_snapshot.json')
        save(work/'provenance.json',dict(source_Level1_raw_audit_sha256=sha(package/'source_Level1_raw_audit.json'),source_parent_CONTCAR_sha256=sha(position),actual_PAW_sha256=sha(potcar),actual_PAW_metadata=config['PAW_metadata'],native_certificate_path=str(certificate),native_certificate_sha256=sha(certificate),parent_reoptimized=False))
        rows=[];tensors={}
        for spec in config['records']:
            label=spec['label'];leaf=work/label;leaf.mkdir()
            for name in ['INCAR','KPOINTS']:
                shutil.copy2(package/spec['folder']/name,leaf/name)
            if sha(package/spec['folder']/'POSCAR')!=sha(position):raise ValueError('Frozen elastic point belongs to another parent')
            state.update(stage='actual_GPU_'+label,record=spec);save(work/'status.json',state)
            values=run(leaf,position,potcar)
            require_normal_gpu_termination((leaf/'OUTCAR').read_bytes(),(leaf/'vasp.stdout').read_bytes());require_same_paw((leaf/'vasprun.xml').read_bytes(),signature)
            actual=charge_and_result(leaf)
            if actual['charge_e']!=0 or actual['NELECT']!=meta['NELECT']:raise ValueError('Actual native charge differs')
            tensor=read_native_tensor(leaf/'OUTCAR');tensors[label]=tensor
            rows.append(dict(spec=spec,quantum=values,Cij_GPa=tensor.tolist(),POSCAR_sha256=sha(leaf/'POSCAR'),XML_sha256=sha(leaf/'vasprun.xml'),OUTCAR_sha256=sha(leaf/'OUTCAR'),actual_charge_e=actual['charge_e'],actual_NELECT=actual['NELECT']))
            save(work/'partial_result.json',dict(results=rows))
        ref=tensors['base0075'];limit=config['relative_tensor_difference_limit']
        checks=dict(displacement_halving=assess_tensor(tensors['base015'],ref,limit,denominator='result'),cutoff=assess_tensor(ref,tensors['cut_high'],limit,denominator='reference'),kpoint=assess_tensor(ref,tensors['kfine'],limit,denominator='reference'))
        accepted=all(r['accepted'] for r in checks.values())
        save(work/'result.json',dict(source=meta,results=rows,Cij_GPa=ref.tolist(),controls=checks,numerical_elastic_QA_passed=accepted,properties=vrh((ref+ref.T)/2) if accepted else None,parent_reoptimized=False,full_phonon_stability_verified=False,fracture_toughness=None,B_over_G_is_fracture_toughness=False,ionic_conductivity_S_cm=None,requires_independent_raw_audit=True,multiobjective_ranking_admitted=False))
        state['stage']='native_elastic_complete_requires_raw_audit' if accepted else 'native_elastic_numerical_or_Born_review_required';save(work/'status.json',state)
    except Exception as exc:
        state.update(stage='failed_requires_review',error=str(exc));save(work/'status.json',state);raise


if __name__=='__main__':main()
