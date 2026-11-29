"""Share atomic claims so running workers can take new cases before old elastic backlog."""
import hashlib,importlib.util,json,os,subprocess,tempfile,threading
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1];REMOTE='<HPC_ROOT>/sei_inverse_design'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def remote(cmd):return subprocess.check_output(['ssh','battery-server',cmd],text=True)
def load_worker(path,name):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
def verify_shared_claims():
    a=load_worker(ROOT/'deployment/sei_continuous_GPU_20261116/worker.py','shared_a')
    b=load_worker(ROOT/'deployment/sei_catalog_missing_continuous_20261117/worker.py','shared_b')
    with tempfile.TemporaryDirectory(prefix='sei_multi_queue_') as tmp:
        root=Path(tmp);package=root/'deployment/p';package.mkdir(parents=True);manifest=package/'manifest.json';manifest.write_text(json.dumps(dict(materials=[dict(case='case'+str(i)) for i in range(24)],files={})))
        tasks=[dict(id='t'+str(i),package='p',index=i,driver='fake.py',manifest_sha256=sha(manifest)) for i in range(24)]
        for m,name,subset in [(a,'queue_a',tasks),(b,'queue_b',tasks[8:16])]:
            m.ROOT=root;m.STATE=root/'state';m.QUEUE=root/name;m.QUEUE.mkdir();(m.QUEUE/'tasks.json').write_text(json.dumps(dict(tasks=subset)));m.archive=lambda *args:dict(test_only=True)
        seen=[];lock=threading.Lock()
        def fake(command,**kwargs):
            if command[0]=='sacct':return SimpleNamespace(returncode=0,stdout='999999|RUNNING|0:0\n')
            with lock:seen.append(kwargs['env']['SEI_CONTINUOUS_TASK_ID'])
            return SimpleNamespace(returncode=0)
        with patch.dict(os.environ,SLURM_JOB_ID='999999',CUDA_VISIBLE_DEVICES='0'),patch.object(a.subprocess,'run',side_effect=fake):
            with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(lambda m:m.main(),[a,b,a,b]))
        assert len(seen)==len(set(seen))==24
        assert len(list((root/'state').glob('*/status.json')))==24
        return dict(passed=True,queues=2,simultaneous_workers=4,unique_tasks=24,duplicate_executions=0,real_DFT_calls=0)
def main():
    output=ROOT/'results/catalog_shared_priority_20261117.json'
    if output.exists():raise FileExistsError('Existing priority publication retained')
    test=verify_shared_claims();pending=remote('scontrol show job 196946 -o');assert 'JobState=PENDING' in pending
    secondary=ROOT/'deployment/sei_catalog_missing_continuous_20261117';worker=secondary/'worker.py'
    old_worker=worker.read_text();assert 'STATE=ROOT/"campaigns/sei_catalog_missing_continuous_20261117"' in old_worker
    code=old_worker.replace('STATE=ROOT/"campaigns/sei_catalog_missing_continuous_20261117"','STATE=ROOT/"campaigns/sei_continuous_GPU_20261116"')
    compile(code,str(worker),'exec');worker.write_text(code,encoding='utf-8',newline='\n')
    subprocess.run(['scp',str(worker),'battery-server:'+REMOTE+'/deployment/'+secondary.name+'/worker.py'],check=True)
    assert remote('cat '+REMOTE+'/deployment/'+secondary.name+'/worker.py').encode()==worker.read_bytes()
    queue=ROOT/'deployment/sei_continuous_GPU_20261116/tasks.json';old=queue.read_bytes();cfg=json.loads(old)
    assert len(cfg['tasks'])==535 and json.loads(remote('cat '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.json'))==cfg
    additions=json.loads((secondary/'tasks.json').read_bytes())['tasks'];assert len(additions)==41
    assert not ({t['id'] for t in additions}&{t['id'] for t in cfg['tasks']})
    cfg['tasks'][7:7]=additions;assert len(cfg['tasks'])==576
    snapshot=ROOT/'results/catalog_priority_previous_535_queue_20261117.json';snapshot.write_bytes(old)
    staged=queue.with_suffix('.priority.next.json');staged.write_text(json.dumps(cfg,indent=2),encoding='utf-8')
    subprocess.run(['scp',str(staged),'battery-server:'+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.priority.next.json'],check=True)
    remote('mv '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.priority.next.json '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.json')
    assert json.loads(remote('cat '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.json'))==cfg
    staged.replace(queue)
    report=dict(created_utc=datetime.now(timezone.utc).isoformat(),shared_atomic_claim_test=test,secondary_job=196946,secondary_worker_sha256=sha(worker),secondary_job_pending_when_worker_updated=True,active_queue_tasks=576,additional_dual_GPU_tasks=2,total_unique_tasks=578,active_queue_sha256=sha(queue),inserted_single_GPU_tasks=41,original_frozen_resume_snapshot_modified=False,existing_jobs_cancelled=False,shared_STATE='campaigns/sei_continuous_GPU_20261116',fallback_queue='deployment/sei_catalog_missing_continuous_20261117/tasks.json',note='Pending original resumers may restore historical535; separate41 queue preserves new tasks, both queues share atomic claims so neither restoration nor overlapping lists creates duplicate execution.')
    output.write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report))
if __name__=='__main__':main()
