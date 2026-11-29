"""Validate source identity, charge, geometry and independent numerical-control design."""
import ast,hashlib,json
from collections import defaultdict
from datetime import datetime,timezone
from pathlib import Path
from pymatgen.io.vasp import Incar,Poscar
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    queue=ROOT/'deployment/sei_continuous_GPU_20261116';tasks=json.loads((queue/'tasks.json').read_bytes())['tasks']
    assert len({t['id'] for t in tasks})==len(tasks)
    parents=defaultdict(dict);packages={}
    for task in tasks:
        package=ROOT/'deployment'/task['package']
        assert sha(package/'manifest.json')==task['manifest_sha256']
        if task['package'] not in packages:
            cfg=json.loads((package/'manifest.json').read_bytes())
            for name,digest in cfg['files'].items():assert sha(package/name)==digest,name
            for path in package.glob('*.py'):ast.parse(path.read_text(encoding='utf-8-sig'))
            packages[task['package']]=cfg
        cfg=packages[task['package']];entry=cfg['materials'][task['index']]
        if task.get('property')!='relaxed_ion_native_elastic_tensor':continue
        audit=json.loads((package/entry['audit']).read_bytes());point=entry['point'];folder=package/entry['folder']
        assert sha(folder/'POSCAR')==audit['actual_relaxed_parent_CONTCAR_sha256']
        poscar=Poscar.from_file(folder/'POSCAR');inc=Incar.from_file(folder/'INCAR')
        assert len(poscar.structure)==audit['source_case']['atoms']
        nelect=sum(s['atomspertype']*s['valence'] for s in audit['actual_PAW_signature'])
        assert inc['NELECT']==nelect==audit['source_case']['NELECT']
        assert inc['IBRION']==6 and inc['ISIF']==3 and inc['NFREE']==2 and inc['ISPIN']==1
        assert inc['EDIFF']<=1e-9 and inc['ENCUT']==point['ENCUT_eV'] and inc['POTIM']==point['POTIM']
        parents[entry['source_work']][point['label']]=point
    for points in parents.values():
        assert set(points)=={'base015','base0075','cut_high','kfine'}
        base=points['base0075'];coarse=points['base015'];cut=points['cut_high'];fine=points['kfine']
        assert coarse['POTIM']==2*base['POTIM']
        assert coarse['ENCUT_eV']==base['ENCUT_eV'] and coarse['kmesh']==base['kmesh']
        assert cut['ENCUT_eV']==base['ENCUT_eV']+100 and cut['kmesh']==base['kmesh'] and cut['POTIM']==base['POTIM']
        assert fine['ENCUT_eV']==base['ENCUT_eV'] and all(b>a for a,b in zip(base['kmesh'],fine['kmesh'])) and fine['POTIM']==base['POTIM']
    result=dict(checked_utc=datetime.now(timezone.utc).isoformat(),passed=True,total_tasks=len(tasks),elastic_parents=len(parents),elastic_points=sum(len(p) for p in parents.values()),packages=list(packages),source_charge_geometry_and_control_independence_verified=True,task_manifest_sha256=sha(queue/'tasks.json'),worker_sha256=sha(queue/'worker.py'),sbatch_sha256=sha(ROOT/'scripts/sei_continuous_GPU_20261116.sbatch'),DFT_results_generated_or_admitted_by_this_check=False)
    (ROOT/'results/continuous_GPU_input_validation_20261116.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result))
if __name__=='__main__':main()
