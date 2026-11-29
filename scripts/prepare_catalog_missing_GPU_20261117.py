"""Freeze overlooked failed parents, Cu magnetic relaxations and large-cell probes."""
import copy,hashlib,json,shutil,sqlite3,subprocess
from pathlib import Path
from datetime import datetime,timezone
from pymatgen.io.vasp import Poscar
from build_sei_crystal_database import normalize
from prepare_cu_crystal_spin_probe_GPU_v1 import make_probes
from crystal_level1_contract import gamma_mesh
ROOT=Path(__file__).resolve().parents[1];REMOTE='<HPC_ROOT>/sei_inverse_design'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def remote(cmd):return subprocess.check_output(['ssh','battery-server',cmd],text=True)
def freeze(folder,cfg):
    cfg['files']={p.relative_to(folder).as_posix():sha(p) for p in folder.rglob('*') if p.is_file() and p.name!='manifest.json' and '__pycache__' not in p.parts}
    (folder/'manifest.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
def make_queue(name,tasks,gpus):
    folder=ROOT/'deployment'/name;folder.mkdir()
    original=(ROOT/'deployment/gamma_priority_resume_GPU_20261117/worker.py').read_text()
    worker=original.replace('QUEUE=ROOT/"deployment/sei_continuous_GPU_20261116"',f'QUEUE=ROOT/"deployment/{name}"').replace('STATE=ROOT/"campaigns/sei_continuous_GPU_20261116"',f'STATE=ROOT/"campaigns/{name}"')
    assert 'QUEUE=ROOT/"deployment/'+name+'"' in worker and 'STATE=ROOT/"campaigns/'+name+'"' in worker
    (folder/'worker.py').write_text(worker,encoding='utf-8',newline='\n')
    (folder/'tasks.json').write_text(json.dumps(dict(tasks=tasks),indent=2),encoding='utf-8')
    batch=f'''#!/bin/bash
#SBATCH --job-name=sei_catalog_cont_{gpus}GPU
#SBATCH --partition=gpu
#SBATCH --gres=gpu:{gpus}
#SBATCH --nodes=1
#SBATCH --ntasks={gpus}
#SBATCH --cpus-per-task=2
#SBATCH --nice=0
#SBATCH --no-requeue
#SBATCH --output={REMOTE}/logs/{name}_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL={REMOTE}/runtime/VASP_GPU_approved.json
exec {REMOTE}/runtime/chunked_recovery_env_v3/bin/python {REMOTE}/deployment/{name}/worker.py
'''
    (folder/'run.sbatch').write_text(batch,encoding='utf-8',newline='\n')
    return folder
def main():
    receipt_path=ROOT/'results/catalog_missing_GPU_submission_20261117.json'
    if receipt_path.exists():raise FileExistsError('Existing receipt retained; inspect before resubmitting')
    template=ROOT/'deployment/sei_cause_repair_wave4_20261116'
    cfg=json.loads((template/'manifest.json').read_bytes())
    package=ROOT/'deployment/sei_missing_parent_and_Cu_relax_20261117';package.mkdir()
    for p in template.glob('*.py'):shutil.copy2(p,package/p.name)
    entries=[];proofs=[]
    for wave,index,job in [(4,0,196071),(4,1,196086),(4,2,196087),(5,0,196088)]:
        old=ROOT/f'deployment/crystal_cohort_level1_GPU_wave{wave}_v1';oldcfg=json.loads((old/'manifest.json').read_bytes());e=copy.deepcopy(oldcfg['materials'][index])
        scheduler=remote(f'sacct -X -j {job} -n -P -o JobIDRaw,State,ExitCode,NodeList');assert scheduler.strip().startswith(f'{job}|FAILED|1:0|')
        state=json.loads(remote(f"cat {REMOTE}/campaigns/crystal_level1_GPU_wave{wave}_v1/{e['case']}/job_{job}/status.json"))
        assert state['source']==e and state['package_manifest_sha256']==sha(old/'manifest.json') and '137' in state['error']
        proof=dict(source_job=job,scheduler=scheduler,status=state,cause='VASP exit137; exact underlying cause not proven',remedy='fresh original geometry, 2 ionic steps per process, EDIFFG0 and external simultaneous force/stress gates; original cut/k scans retained')
        proofs.append(proof);e['recovery_evidence']=proof;e['repair_ALGO']='Normal'
        shutil.copytree(old/e['case'],package/e['case']);entries.append(e)
    cu=ROOT/'deployment/cu_crystal_spin_probe_GPU_v1';cu_cfg=json.loads((cu/'manifest.json').read_bytes())
    source_audit=ROOT/'results/cu_repaired_archives_20261114/independent_spin_raw_audit.json'
    audited={r['case']:r for r in json.loads(source_audit.read_bytes())};assert len(audited)==11
    shutil.copy2(source_audit,package/'source_Cu_spin_raw_audit.json')
    for original in cu_cfg['materials']:
        assert set(audited[original['case']]['raw_checks'])==set(original['probes'])
        for label,moments in original['probes'].items():
            e=copy.deepcopy(original);e['case']=original['case']+'_'+label;e['POSCAR']=e['case']+'/POSCAR';e['spin_probe_label']=label;e['spin_moments']=moments
            e['source_fixed_geometry_spin_audit_sha256']=sha(source_audit);e['source_spin_package_manifest_sha256']=sha(cu/'manifest.json')
            e['method_branch']='matched_collinear_PBE_spin_branch_relaxation_no_U_no_SOC';e['magnetic_ground_state_claimed']=False
            e['repair_ALGO']='Normal';out=package/e['case'];out.mkdir();shutil.copy2(cu/original['case']/'POSCAR',out/'POSCAR');shutil.copy2(cu/original['case']/'source.cif',out/'source.cif')
            assert len(Poscar.from_file(out/'POSCAR').structure)==e['atoms']
            if moments is not None:assert len(moments)==e['atoms']
            entries.append(e)
    code=(package/'run_crystal_cohort_level1_GPU_v1.py').read_text().replace('sei_cause_repair_wave4_20261116',package.name)
    needle="            if fields['ALGO']=='All':fields.update(TIME=.05)"
    replacement="""            if 'spin_probe_label' in entry:
                moments=entry['spin_moments']
                fields.update(ISPIN=1 if moments is None else 2,ISYM=0)
                if moments is not None:fields['MAGMOM']=' '.join(map(str,moments))
            if fields['ALGO']=='All':fields.update(TIME=.05)"""
    assert needle in code;code=code.replace(needle,replacement)
    needle="            quantum=charge_and_result(folder)"
    replacement="""            quantum=charge_and_result(folder)
            if 'spin_probe_label' in entry:
                import xml.etree.ElementTree as ET
                actual_parameters=ET.parse(folder/'vasprun.xml').getroot().find('parameters')
                if int(actual_parameters.find(\".//i[@name='ISPIN']\").text)!=fields['ISPIN']:
                    raise ValueError('Executed spin channel differs from frozen branch')"""
    assert needle in code;code=code.replace(needle,replacement);compile(code,str(package/'run_crystal_cohort_level1_GPU_v1.py'),'exec')
    (package/'run_crystal_cohort_level1_GPU_v1.py').write_text(code,encoding='utf-8',newline='\n')
    cfg['materials']=entries;cfg['method_scope']='Scalar PBE parent convergence and Cu matched spin branch relaxation; no U/SOC/full phase ground-state claim; independent raw audit required'
    freeze(package,cfg)
    tasks=[dict(id=package.name+'_'+str(i),package=package.name,index=i,driver='run_crystal_cohort_level1_GPU_v1.py',material=e['case'],manifest_sha256=sha(package/'manifest.json'),property='parent_convergence_and_spin_branch_relaxation',scientific_admission=False) for i,e in enumerate(entries)]
    single=make_queue('sei_catalog_missing_continuous_20261117',tasks,1)
    # Both ordered 144-atom sources were explicitly deferred by the old 64-atom pilot.
    large=ROOT/'deployment/Cu2S_144atom_capacity_GPU_20261117';large.mkdir();large_entries=[]
    inventory=json.loads((ROOT/'results/crystal_catalog_PAW/job_195813/report.json').read_bytes());paw={p['species']:p for p in inventory['PAW_metadata']}
    with sqlite3.connect(ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite') as db:
        for material in ('COD:9008287','COD:9015068'):
            formula,raw_path,digest,status=db.execute('select formula,raw_path,raw_sha256,status from single_phase where id=?',(material,)).fetchone()
            assert status=='ordered_level0_only' and sha(ROOT/raw_path)==digest
            qa,structure=normalize(ROOT/raw_path,formula);assert structure is not None and len(structure)==144
            structure,scale,probes=make_probes(structure,material,formula);case=formula+'_'+material.replace(':','_');folder=large/case;folder.mkdir()
            Poscar(structure).write_file(folder/'POSCAR');shutil.copy2(ROOT/raw_path,folder/'source.cif');species=sorted(structure.composition.as_dict());datasets=[paw[s] for s in species]
            large_entries.append(dict(case=case,material_id=material,formula=formula,atoms=144,source_CIF=raw_path,source_CIF_sha256=digest,source_QA=qa,scale=scale,probes=probes,NELECT=sum(structure.composition[s]*p['ZVAL'] for s,p in zip(species,datasets)),kmesh=gamma_mesh(structure.lattice.matrix,.20),species_order=species,PAW_metadata=datasets))
    for p in cu.glob('*.py'):shutil.copy2(p,large/p.name)
    # Reuse the actually executed gamma two-rank TCP helper and rank/GPU binding.
    gamma=ROOT/'deployment/gamma_Li3PO4_initial_endpoint_relax_GPU_v1'
    for name in ('run_bulk_pilot.py','bind_vasp_rank_gpu.py'):shutil.copy2(gamma/name,large/name)
    largecfg=copy.deepcopy(cu_cfg);largecfg.update(materials=large_entries,deferred=[],gpus_required=2,method_scope='144-atom capacity and fixed-geometry scalar-PBE spin starts only; no relaxed parent, modulus, barrier or magnetic ground-state admission')
    freeze(large,largecfg)
    large_tasks=[dict(id=large.name+'_'+str(i),package=large.name,index=i,driver='run_cu_crystal_spin_probe_GPU_v1.py',material=e['case'],manifest_sha256=sha(large/'manifest.json'),property='large_cell_capacity_and_matched_spin_probe',scientific_admission=False) for i,e in enumerate(large_entries)]
    dual=make_queue('sei_large_crystal_continuous_20261117',large_tasks,2)
    result=dict(prepared_utc=datetime.now(timezone.utc).isoformat(),parent_tasks=len(tasks),large_cell_tasks=len(large_tasks),new_tasks=len(tasks)+len(large_tasks),parent_materials=[dict(material=e['material_id'],case=e['case'],atoms=e['atoms']) for e in entries],large_materials=large_entries,old_failure_proofs=proofs,packages=[package.name,large.name],queues=[single.name,dual.name],scientific_admission=False)
    (ROOT/'results/catalog_missing_GPU_preparation_20261117.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(dict(parent_tasks=len(tasks),large_tasks=len(large_tasks),large_meshes=[e['kmesh'] for e in large_entries],prepared=True)))
if __name__=='__main__':main()
