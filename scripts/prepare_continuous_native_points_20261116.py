"""Freeze every ready cohort parent into four independently recoverable elastic points."""
import argparse,hashlib,json,shutil,zipfile
from pathlib import Path,PurePosixPath
from pymatgen.io.vasp import Incar,Poscar
from audit_closed_level1_GPU_case_v1 import audit_case
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    parser=argparse.ArgumentParser();parser.add_argument('--batch',type=int,default=1);args=parser.parse_args()
    if args.batch<1:raise ValueError('Positive batch required')
    suffix='' if args.batch==1 else '_batch'+str(args.batch)
    case='sei_ready_parent_elastic_GPU_20261116'+suffix;package=ROOT/'deployment'/case
    if (package/'manifest.json').exists():raise FileExistsError('Frozen package retained')
    package.mkdir(exist_ok=True)
    helper=ROOT/'deployment/LiOH_Level2_native_GPU_v1'
    previous=json.loads((helper/'manifest.json').read_bytes())
    for name in previous['files']:
        if '/' not in name and name.endswith('.py') and name!='run_Level1_parent_native_elastic_GPU_v2.py':shutil.copy2(helper/name,package/name)
    driver='run_continuous_native_point_20261116.py';shutil.copy2(ROOT/'scripts'/driver,package/driver)
    excluded={json.loads(p.read_bytes())['metadata']['source_work'] for p in (ROOT/'deployment').glob('*Level2_native_GPU_v1/manifest.json')}
    existing_queue=json.loads((ROOT/'deployment/sei_continuous_GPU_20261116/tasks.json').read_bytes())
    for previous_package in {t['package'] for t in existing_queue['tasks'] if t.get('property')=='relaxed_ion_native_elastic_tensor'}:
        excluded.update(e['source_work'] for e in json.loads((ROOT/'deployment'/previous_package/'manifest.json').read_bytes())['materials'])
    entries=[];parents=[];skipped=[]
    for path in sorted((ROOT/'results').rglob('analysis.json')):
        audit=json.loads(path.read_bytes())
        if audit.get('raw_level1_parent_and_controls_audit_passed') is not True:continue
        source=str(PurePosixPath(audit['actual_final_static_XML_member']).parent.parent)
        if source in excluded:skipped.append(dict(case=audit['case'],reason='existing dedicated native package retained'));continue
        if any(p['source_work']==source for p in parents):continue
        receipt=audit['source_archive_receipt'];archive=ROOT/receipt['local_file']
        if sha(archive)!=receipt['sha256'] or archive.stat().st_size!=receipt['bytes']:raise ValueError('Source public archive changed')
        # Replay the existing independent raw auditor, including all SCF/PAW/geometry/control gates.
        receipt_path=path.parent/'collection_receipt.json'
        if audit.get('recovery_campaign')=='sulfate_Level1_8step_isolated_GPU_v2':
            from audit_sulfate_isolated_Level1_v2 import audit as audit_sulfate
            replay=json.loads(json.dumps(audit_sulfate(receipt_path=receipt_path),allow_nan=False))
        elif audit.get('recovery_campaign')=='oxalate_Level1_closed_restart_GPU_v3':
            from audit_oxalate_closed_restart_20261118 import audit as audit_oxalate
            replay=json.loads(json.dumps(audit_oxalate(receipt_path),allow_nan=False))
        else:replay=json.loads(json.dumps(audit_case(ROOT,receipt_path),allow_nan=False))
        dynamic={'analyzer_sha256','checked_utc'}
        if {k:v for k,v in replay.items() if k not in dynamic}!={k:v for k,v in audit.items() if k not in dynamic}:raise ValueError('Retained audit no longer replays: '+str(path))
        with zipfile.ZipFile(archive) as z:
            poscar=z.read(audit['actual_relaxed_parent_CONTCAR_member'])
            source_incar=z.read(source+'/final_static/INCAR').decode()
        if hashlib.sha256(poscar).hexdigest()!=audit['actual_relaxed_parent_CONTCAR_sha256']:raise ValueError('Frozen parent bytes differ')
        raw=Incar.from_str(source_incar)
        if raw.get('ISPIN',1)!=1 or raw.get('GGA')!='Pe':
            if str(raw.get('GGA','')).upper()!='PE' or raw.get('ISPIN',1)!=1:raise ValueError('Only qualified scalar nonspin PBE branch supported')
        audit_name=audit['case']+'/source_raw_audit.json';out=package/audit['case'];out.mkdir(exist_ok=True)
        shutil.copy2(path,out/'source_raw_audit.json')
        cut=audit['final_reference']['ENCUT_eV'];mesh=audit['final_reference']['kmesh']
        specs=[dict(label='base015',ENCUT_eV=cut,kmesh=mesh,POTIM=.015),dict(label='base0075',ENCUT_eV=cut,kmesh=mesh,POTIM=.0075),dict(label='cut_high',ENCUT_eV=cut+100,kmesh=mesh,POTIM=.0075),dict(label='kfine',ENCUT_eV=cut,kmesh=[v+2 for v in mesh],POTIM=.0075)]
        for spec in specs:
            folder=out/spec['label'];folder.mkdir(exist_ok=True);(folder/'POSCAR').write_bytes(poscar)
            fields=dict(raw);fields.update(EDIFF=1e-9,IBRION=6,ISIF=3,NFREE=2,NSW=1,POTIM=spec['POTIM'],ENCUT=spec['ENCUT_eV'],NELM=240,NCORE=1,NPAR=1,KPAR=1,LWAVE=False,LCHARG=False)
            Incar(fields).write_file(folder/'INCAR');(folder/'KPOINTS').write_text('Frozen audited parent native elastic mesh\n0\nGamma\n'+' '.join(map(str,spec['kmesh']))+'\n0 0 0\n',encoding='ascii')
            entries.append(dict(case=audit['case']+'_'+spec['label'],parent_case=audit['case'],source_work=source,audit=audit_name,folder=folder.relative_to(package).as_posix(),point=spec))
        parents.append(dict(case=audit['case'],source_work=source,source_audit=path.relative_to(ROOT).as_posix(),source_audit_sha256=sha(path),points=4,atoms=audit['source_case']['atoms']))
    cfg=dict(materials=entries,PAW_archive=previous['PAW_archive'],required_GPU_binary_sha256=previous['required_GPU_binary_sha256'],workflow=previous['workflow'],relative_tensor_difference_limit=.05,asymmetry_limit_GPa=.1,full_phonon_stability_verified=False,CPU_scientific_fallback=False,scientific_admission=False)
    cfg['files']={p.relative_to(package).as_posix():sha(p) for p in package.rglob('*') if p.is_file()}
    (package/'manifest.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
    queue=ROOT/'deployment/sei_continuous_GPU_20261116/tasks.json';tasks=json.loads(queue.read_bytes())
    for index,e in enumerate(entries):tasks['tasks'].append(dict(id=case+'_'+str(index),package=case,index=index,driver=driver,manifest_sha256=sha(package/'manifest.json'),material=e['parent_case'],property='relaxed_ion_native_elastic_tensor',point=e['point'],scientific_admission=False))
    staged=queue.with_suffix('.next.json');staged.write_text(json.dumps(tasks,indent=2),encoding='utf-8');staged.replace(queue)
    (ROOT/'results'/('continuous_ready_elastic_inventory_20261116'+suffix+'.json')).write_text(json.dumps(dict(parents=parents,skipped=skipped,parent_count=len(parents),native_point_count=len(entries),total_continuous_tasks=len(tasks['tasks'])),indent=2),encoding='utf-8')
    print(json.dumps(dict(parents=len(parents),native_points=len(entries),total_queue=len(tasks['tasks']))))
if __name__=='__main__':main()
