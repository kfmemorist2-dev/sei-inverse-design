import hashlib,importlib.util,json,os,shlex,sqlite3,subprocess,tempfile
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]
def main():
    folder=ROOT/'deployment/gamma_priority_resume_GPU_20261117';receipt=json.loads((ROOT/'results/gamma_priority_drain_resume_20261117.json').read_bytes())
    assert hashlib.sha256((folder/'full_tasks.json').read_bytes()).hexdigest()==receipt['full_queue_sha256']
    assert hashlib.sha256((folder/'worker.py').read_bytes()).hexdigest()==receipt['frozen_worker_sha256']
    script=(folder/'resume.sbatch').read_text();line=next(x for x in script.splitlines() if x.startswith('printf '));args=shlex.split(line)
    assert args[1]=='%s  %s'+chr(92)+'n' and args[2]==receipt['full_queue_sha256'] and args[4]==receipt['frozen_worker_sha256']
    subprocess.run(['ssh','battery-server','bash -n <HPC_ROOT>/sei_inverse_design/deployment/gamma_priority_resume_GPU_20261117/resume.sbatch'],check=True)
    live=subprocess.check_output(['ssh','battery-server',f"scontrol show job {receipt['resume_array']} -o"],text=True)
    assert 'afterany:196891' in live and 'after:196733' in live and 'JobState=PENDING' in live
    active=json.loads(subprocess.check_output(['ssh','battery-server','cat <HPC_ROOT>/sei_inverse_design/deployment/sei_continuous_GPU_20261116/tasks.json'],text=True))
    assert len(active['tasks'])==6 and active['mode']=='finish_current_cases_then_exit'
    spec=importlib.util.spec_from_file_location('draining_worker',folder/'worker.py');worker=importlib.util.module_from_spec(spec);spec.loader.exec_module(worker)
    with tempfile.TemporaryDirectory(prefix='sei_drain_test_') as tmp:
        root=Path(tmp);queue=root/'queue';queue.mkdir();state=root/'state';state.mkdir();(queue/'tasks.json').write_text(json.dumps(active))
        for task in active['tasks']:(state/task['id']).mkdir()
        worker.ROOT=root;worker.QUEUE=queue;worker.STATE=state
        with patch.dict(os.environ,SLURM_JOB_ID='999999',CUDA_VISIBLE_DEVICES='0'),patch.object(worker.subprocess,'run',side_effect=AssertionError('Drained worker attempted another calculation')):worker.main()
    db=sqlite3.connect(ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite');integrity=db.execute('PRAGMA integrity_check').fetchall();foreign=db.execute('PRAGMA foreign_key_check').fetchall();db.close();assert integrity==[('ok',)] and foreign==[]
    result=dict(passed=True,active_claims=6,deferred_full_tasks=535,drained_worker_exits_without_new_DFT_verified=True,frozen_resumer_hashes_and_shell_syntax_verified=True,actual_controller_dependency_verified=True,current_jobs_cancelled=False,database_integrity='ok',database_foreign_key_errors=[],resume_array=receipt['resume_array'])
    (ROOT/'results/gamma_drain_validation_20261117.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result))
if __name__=='__main__':main()
