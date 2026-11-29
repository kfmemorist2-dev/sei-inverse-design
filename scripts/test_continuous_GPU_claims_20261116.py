"""Exercise concurrent claims and failed-reference propagation without running DFT."""
import hashlib,importlib.util,json,os,tempfile,threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace
ROOT=Path(__file__).resolve().parents[1]
def main():
    path=ROOT/'deployment/sei_continuous_GPU_20261116/worker.py'
    spec=importlib.util.spec_from_file_location('worker_test',path);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    with tempfile.TemporaryDirectory(prefix='sei_claim_regression_') as temp:
        root=Path(temp);queue=root/'queue';queue.mkdir();package=root/'deployment/p';package.mkdir(parents=True)
        materials=[dict(case='case'+str(i)) for i in range(32)]
        manifest=package/'manifest.json';manifest.write_text(json.dumps(dict(materials=materials,files={})))
        digest=hashlib.sha256(manifest.read_bytes()).hexdigest()
        tasks=[dict(id='task'+str(i),package='p',index=i,driver='fake.py',manifest_sha256=digest) for i in range(32)]
        tasks[1]['depends_on']='task0';tasks[2]['depends_on']='task0'
        for i in range(4,32):tasks[i]['depends_on']='task3'
        (queue/'tasks.json').write_text(json.dumps(dict(tasks=tasks)))
        module.ROOT=root;module.QUEUE=queue;module.STATE=root/'state'
        seen=[];lock=threading.Lock()
        def fake_run(command,**kwargs):
            if command[0]=='sacct':return SimpleNamespace(returncode=0,stdout='999999|RUNNING|0:0\n')
            with lock:seen.append(kwargs['env']['SEI_CONTINUOUS_TASK_ID'])
            return SimpleNamespace(returncode=1 if kwargs['env']['SEI_CONTINUOUS_TASK_ID']=='task0' else 0)
        module.archive=lambda *args:dict(test_only=True)
        with patch.dict(os.environ,SLURM_JOB_ID='999999',CUDA_VISIBLE_DEVICES='0'),patch.object(module.subprocess,'run',side_effect=fake_run):
            with ThreadPoolExecutor(max_workers=6) as pool:list(pool.map(lambda _:module.main(),range(6)))
        states={p.parent.name:json.loads(p.read_bytes()) for p in module.STATE.glob('*/status.json')}
        assert len(states)==32 and len(seen)==len(set(seen))==30
        assert 'task1' not in seen and 'task2' not in seen
        assert states['task1']['stage']==states['task2']['stage']=='blocked_on_failed_reference_requires_cause_review'
        assert all(s.get('finished_utc') and s['scientific_admission'] is False for s in states.values())
        orphan=module.STATE/'interrupted';orphan.mkdir();module.save(orphan/'status.json',dict(worker_job='999998',stage='claimed',scientific_admission=False))
        raw=orphan/'preserved_raw.txt';raw.write_text('original evidence')
        with patch.object(module.subprocess,'run',return_value=SimpleNamespace(returncode=0,stdout='999998|FAILED|137:0\n')):module.audit_interrupted_claims()
        assert json.loads((orphan/'status.json').read_bytes())['stage']=='interrupted_worker_requires_cause_review'
        assert raw.read_text()=='original evidence'
    record=dict(passed=True,simultaneous_workers=6,tasks=32,actual_fake_executions=30,duplicate_executions=0,failed_reference_controls_not_executed=2,interrupted_claim_closed_only_after_scheduler_terminal_proof=True,real_DFT_calls=0,worker_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    (ROOT/'results/continuous_claim_concurrency_test_20261116.json').write_text(json.dumps(record,indent=2),encoding='utf-8');print(json.dumps(record))
if __name__=='__main__':main()
