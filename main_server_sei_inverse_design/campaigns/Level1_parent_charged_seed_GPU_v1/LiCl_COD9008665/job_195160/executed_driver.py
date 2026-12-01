"""GPU-only charged LiCl seed precision; no endpoint relaxation or barrier admission."""
from pathlib import Path
import hashlib,json,os,shutil,socket,tarfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from run_bulk_pilot import run
from crystal_level1_contract import require_GPU_environment,static_difference
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(v,indent=2,allow_nan=False));tmp.replace(p)

def main():
    require_GPU_environment(os.environ)
    package=Path(__file__).resolve().parent;config=json.loads((package/'manifest.json').read_bytes());meta=config['metadata']
    for name,digest in config['files'].items():
        if sha(package/name)!=digest:raise ValueError('Frozen charged-seed input/helper differs')
    if meta['case']!='LiCl_COD9008665' or meta['atoms']!=53 or meta['charge_e']!=-1 or meta['NELECT']!=268:raise ValueError('Wrong explicitly frozen vacancy model')
    approval=json.loads(Path(os.environ['SEI_VASP_GPU_APPROVAL']).read_bytes())
    if not approval['accepted'] or approval['binary_sha256']!=config['required_GPU_binary_sha256']:raise ValueError('Wrong actual GPU backend')
    source=ROOT/meta['source_work'];audit=json.loads((package/'source_Level1_raw_audit.json').read_bytes())
    if not audit['raw_level1_parent_and_controls_audit_passed'] or sha(source/'relax2/CONTCAR')!=meta['source_parent_CONTCAR_sha256'] or sha(source/'final_static/vasprun.xml')!=meta['source_final_static_XML_sha256']:raise ValueError('Actual admitted neutral parent differs')
    neutral=charge_and_result(source/'final_static')
    if neutral['charge_e']!=0 or neutral['NELECT']!=10 or float(np.linalg.norm(neutral['forces_eV_A'],axis=1).max())>.005 or float(abs(neutral['stress_VASP_kbar']).max())*.1>.05:raise ValueError('Neutral source gates failed')
    base=ROOT/'campaigns/Level1_parent_charged_seed_GPU_v1'/meta['case'];base.mkdir(parents=True,exist_ok=False)
    work=base/('job_'+os.environ['SLURM_JOB_ID']);work.mkdir();state=dict(stage='private_PAW_preflight',Slurm_job=os.environ['SLURM_JOB_ID'],hostname=socket.gethostname(),source=meta,package_manifest_sha256=sha(package/'manifest.json'),CPU_scientific_fallback=False)
    save(work/'status.json',state);save(work/'frozen_manifest.json',config);shutil.copy2(Path(__file__),work/'executed_driver.py')
    try:
        blocks=[]
        with tarfile.open(config['PAW_archive'],'r:gz') as archive:
            for row in config['PAW_metadata']:
                handle=archive.extractfile(row['species']+'/POTCAR')
                if handle is None:raise ValueError('Private PAW component absent')
                payload=handle.read()
                if hashlib.sha256(payload).hexdigest()!=row['sha256']:raise ValueError('Private PAW component changed')
                blocks.append(payload)
        potcar=work/'POTCAR';potcar.write_bytes(b''.join(blocks))
        if potcar.read_bytes()!=(source/'POTCAR').read_bytes():raise ValueError('Charged PAW differs from actual neutral source')
        save(work/'provenance.json',dict(source_parent_CONTCAR_sha256=meta['source_parent_CONTCAR_sha256'],actual_PAW_sha256=sha(potcar),actual_PAW_metadata=config['PAW_metadata'],parent_relaxation_repeated=False,seed_relaxed=False))
        signature=config['actual_charged_XML_PAW_signature'];rows=[]
        for spec in config['records']:
            label=spec['label'];leaf=work/label;leaf.mkdir()
            for name in ['INCAR','KPOINTS']:shutil.copy2(package/spec['folder']/name,leaf/name)
            state.update(stage='actual_GPU_static_'+label);save(work/'status.json',state)
            values=run(leaf,package/'charged_seed_POSCAR',potcar)
            require_normal_gpu_termination((leaf/'OUTCAR').read_bytes(),(leaf/'vasp.stdout').read_bytes());require_same_paw((leaf/'vasprun.xml').read_bytes(),signature)
            q=charge_and_result(leaf)
            if q['charge_e']!=-1 or q['NELECT']!=268 or len(q['forces_eV_A'])!=53:raise ValueError('Actual charged composition differs')
            initial=read(leaf/'POSCAR',format='vasp');actual=read(leaf/'vasprun.xml',format='vasp-xml')
            if initial.get_chemical_symbols()!=actual.get_chemical_symbols() or not np.allclose(initial.cell.array,actual.cell.array,atol=1e-7,rtol=0):raise ValueError('Charged frozen geometry changed')
            _,distance=find_mic(initial.positions-actual.positions,initial.cell,pbc=True)
            if max(distance)>1e-6 or not np.isfinite(q['forces_eV_A']).all():raise ValueError('Charged static seed changed or derivatives nonfinite')
            rows.append(dict(spec=spec,**values,forces_eV_A=q['forces_eV_A'].tolist(),actual_charge_e=q['charge_e'],actual_NELECT=q['NELECT'],XML_sha256=sha(leaf/'vasprun.xml'),OUTCAR_sha256=sha(leaf/'OUTCAR'),POSCAR_sha256=sha(leaf/'POSCAR')))
            save(work/'partial_result.json',dict(results=rows))
        controls={}
        for label in ['cut850','kfine6']:
            other=next(r for r in rows if r['spec']['label']==label);check=static_difference(rows[0],other,53)
            force_change=float(abs(np.asarray(other['forces_eV_A'])-np.asarray(rows[0]['forces_eV_A'])).max())
            check.update(maximum_force_component_change_eV_A=force_change,force_component_change_limit_eV_A=config['force_component_change_limit_eV_A'])
            check['accepted']=bool(check['accepted'] and force_change<=config['force_component_change_limit_eV_A']);controls[label]=check
        passed=all(c['accepted'] for c in controls.values())
        save(work/'result.json',dict(results=rows,controls=controls,charged_unrelaxed_seed_numerical_controls_passed=passed,requires_independent_raw_audit=True,endpoint_relaxed=False,NEB_ready=False,migration_barrier_eV=None,ionic_conductivity_S_cm=None,charged_size_converged=False,charged_spin_state_verified=False,thermodynamic_defect_population_verified=False,multiobjective_ranking_admitted=False))
        state['stage']='charged_seed_static_controls_closed_requires_raw_audit' if passed else 'charged_seed_static_controls_require_numerical_review';save(work/'status.json',state)
    except Exception as exc:state.update(stage='failed_requires_review',error=str(exc));save(work/'status.json',state);raise

if __name__=='__main__':main()
