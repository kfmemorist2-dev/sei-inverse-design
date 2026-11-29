"""Validate frozen scientific identities before submitting two sequential GPU workers."""
import ast,hashlib,json,subprocess
from pathlib import Path
from datetime import datetime,timezone
from pymatgen.io.vasp import Poscar
ROOT=Path(__file__).resolve().parents[1];REMOTE='<HPC_ROOT>/sei_inverse_design'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def remote(cmd):return subprocess.check_output(['ssh','battery-server',cmd],text=True)
def main():
    target=ROOT/'results/catalog_missing_GPU_submission_20261117.json'
    if target.exists():raise FileExistsError('Submission receipt exists: do not duplicate')
    preparation=json.loads((ROOT/'results/catalog_missing_GPU_preparation_20261117.json').read_bytes())
    checked=[];seen=set()
    for queue in preparation['queues']:
        folder=ROOT/'deployment'/queue;tasks=json.loads((folder/'tasks.json').read_bytes())['tasks']
        ast.parse((folder/'worker.py').read_text());batch=(folder/'run.sbatch').read_text()
        assert '#SBATCH --partition=gpu' in batch and '--nodelist' not in batch and '--exclusive' not in batch and '--mem' not in batch and '--time' not in batch
        for task in tasks:
            assert task['id'] not in seen;seen.add(task['id']);package=ROOT/'deployment'/task['package'];cfg=json.loads((package/'manifest.json').read_bytes())
            assert sha(package/'manifest.json')==task['manifest_sha256']
            for name,digest in cfg['files'].items():assert sha(package/name)==digest,name
            entry=cfg['materials'][task['index']];p=package/entry.get('POSCAR',entry['case']+'/POSCAR');structure=Poscar.from_file(p).structure
            assert len(structure)==entry['atoms'] and structure.is_ordered
            assert sha(ROOT/entry['source_CIF'])==entry['source_CIF_sha256']
            assert sum(structure.composition[s]*v['ZVAL'] for s,v in zip(entry['species_order'],entry['PAW_metadata']))==entry['NELECT']
            if 'spin_moments' in entry and entry['spin_moments'] is not None:assert len(entry['spin_moments'])==entry['atoms']
            for path in package.glob('*.py'):ast.parse(path.read_text(encoding='utf-8-sig'))
            checked.append(dict(task=task['id'],material_id=entry['material_id'],case=entry['case'],atoms=entry['atoms'],NELECT=entry['NELECT']))
    assert len(checked)==43 and len(seen)==43
    # The original resume array can restore its immutable queue when each member starts.
    # New work uses separate state/queue directories so that restoration cannot erase it.
    for name in preparation['packages']+preparation['queues']:
        subprocess.run(['scp','-r',str(ROOT/'deployment'/name),'battery-server:'+REMOTE+'/deployment/'],check=True)
        manifest=ROOT/'deployment'/name/'manifest.json'
        filename='manifest.json' if manifest.exists() else 'tasks.json'
        assert json.loads(remote('cat '+REMOTE+'/deployment/'+name+'/'+filename))==json.loads((ROOT/'deployment'/name/filename).read_bytes())
    report=dict(created_utc=datetime.now(timezone.utc).isoformat(),checks_passed=True,validated_tasks=checked,new_internal_tasks=43,previous_internal_tasks=535,total_internal_tasks=578,jobs=[],fixed_node_or_GPU_index=False,CPU_DFT_fallback=False,scientific_admission=False)
    target.write_text(json.dumps(report,indent=2),encoding='utf-8')
    for queue,gpus in zip(preparation['queues'],(1,2)):
        script=REMOTE+'/deployment/'+queue+'/run.sbatch';remote('bash -n '+script)
        submitted=remote('sbatch '+script).strip();job=int(submitted.split()[-1])
        report['jobs'].append(dict(queue=queue,gpus=gpus,job=job,submission=submitted))
        target.write_text(json.dumps(report,indent=2),encoding='utf-8')
        report['jobs'][-1]['scheduler']=remote(f'scontrol show job {job} -o')
        target.write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(dict(new_internal_tasks=43,total_internal_tasks=578,jobs=report['jobs'])))
if __name__=='__main__':main()
