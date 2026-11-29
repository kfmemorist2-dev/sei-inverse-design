"""User-authorized graceful drain; resume the full queue only after gamma starts."""
import hashlib,json,shutil,subprocess,zipfile
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[1];REMOTE='<HPC_ROOT>/sei_inverse_design'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def remote(command):return subprocess.check_output(['ssh','battery-server',command],text=True)
def main():
    report_path=ROOT/'results/gamma_priority_drain_resume_20261117.json'
    if report_path.exists():raise FileExistsError('Existing transition retained; poll it instead of resubmitting')
    queue=ROOT/'deployment/sei_continuous_GPU_20261116';before=remote('cat '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.json').encode()
    full=json.loads((queue/'tasks.json').read_bytes());assert json.loads(before)==full
    # Dedicated LiH geometry-only recovery after its independently verified stress failure.
    name='LiH_residual_stress_recovery_GPU_20261117';package=ROOT/'deployment'/name
    shutil.copytree(ROOT/'deployment/LiH_contact_reference_GPU_v1',package)
    cfg=json.loads((package/'manifest.json').read_bytes());review=json.loads((ROOT/'results/LiH_reference_raw_20261117/relaxation_review.json').read_bytes())
    assert review['parent_actual']['max_force_eV_A']==0 and not review['scientific_admission']
    receipt=review['source_archive_receipt'];archive=ROOT/receipt['local_file'];assert sha(archive)==receipt['sha256']
    with zipfile.ZipFile(archive) as z:seed=z.read(review['restart_member'])
    assert hashlib.sha256(seed).hexdigest()==review['restart_sha256']
    (package/cfg['materials'][0]['POSCAR']).write_bytes(seed)
    cfg['materials'][0]['geometry_only_restart_review']=review
    (package/'source_relaxation_review.json').write_text(json.dumps(review,indent=2),encoding='utf-8')
    driver='run_crystal_cohort_level1_GPU_v1.py'
    code=(ROOT/'deployment/sei_cause_repair_wave4_20261116'/driver).read_text().replace('sei_cause_repair_wave4_20261116',name)
    compile(code,str(package/driver),'exec');(package/driver).write_text(code,encoding='utf-8',newline='\n')
    assert 'EDIFFG=0 if relax' in code and 'NSW=2 if relax' in code
    cfg['files']={p.relative_to(package).as_posix():sha(p) for p in package.rglob('*') if p.is_file() and p.name!='manifest.json' and '__pycache__' not in p.parts}
    (package/'manifest.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
    full['tasks'].insert(6,dict(id=name,package=name,index=0,driver=driver,manifest_sha256=sha(package/'manifest.json'),material='LiH_rocksalt',property='contact_reference_residual_stress_recovery',cause='force-zero but residual stress 0.052212502GPa above 0.05 gate',scientific_admission=False))
    assert len({t['id'] for t in full['tasks']})==len(full['tasks'])
    for task in full['tasks']:
        assert sha(ROOT/'deployment'/task['package']/'manifest.json')==task['manifest_sha256']
    # A deferred immutable snapshot keeps all outstanding science materialized.
    transition=ROOT/'deployment/gamma_priority_resume_GPU_20261117';transition.mkdir()
    (transition/'full_tasks.json').write_text(json.dumps(full,indent=2),encoding='utf-8')
    shutil.copy2(queue/'worker.py',transition/'worker.py')
    digest=sha(transition/'full_tasks.json');worker_digest=sha(transition/'worker.py')
    batch=f'''#!/bin/bash
#SBATCH --job-name=sei_resume_after_gamma
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-5%6
#SBATCH --nice=0
#SBATCH --no-requeue
#SBATCH --output={REMOTE}/logs/sei_resume_gamma_%A_%a.log
set -euo pipefail
cd {REMOTE}
printf '%s  %s\\n' '{digest}' 'deployment/gamma_priority_resume_GPU_20261117/full_tasks.json' '{worker_digest}' 'deployment/gamma_priority_resume_GPU_20261117/worker.py' | sha256sum -c -
QUEUE_TMP="{REMOTE}/deployment/sei_continuous_GPU_20261116/tasks.resume.${{SLURM_JOB_ID}}.tmp"
cp deployment/gamma_priority_resume_GPU_20261117/full_tasks.json "$QUEUE_TMP"
mv "$QUEUE_TMP" deployment/sei_continuous_GPU_20261116/tasks.json
export SEI_VASP_GPU_APPROVAL={REMOTE}/runtime/VASP_GPU_approved.json
exec {REMOTE}/runtime/chunked_recovery_env_v3/bin/python {REMOTE}/deployment/gamma_priority_resume_GPU_20261117/worker.py
'''
    (transition/'resume.sbatch').write_text(batch,encoding='utf-8',newline='\n')
    for path in (package,transition):subprocess.run(['scp','-r',str(path),'battery-server:'+REMOTE+'/deployment/'],check=True)
    # Prepare the resumer first, so draining cannot strand the pending science.
    submitted=remote('sbatch --dependency=afterany:196891,after:196733 '+REMOTE+'/deployment/gamma_priority_resume_GPU_20261117/resume.sbatch').strip()
    job=int(submitted.split()[-1]);dependency=remote(f'scontrol show job {job} -o')
    assert 'afterany:196891' in dependency and 'after:196733' in dependency
    # Read every actual claim. A claimed task keeps running regardless of this list.
    raw=remote('cat '+REMOTE+'/campaigns/sei_continuous_GPU_20261116/*/status.json');decoder=json.JSONDecoder();claims=[];remaining=raw.lstrip()
    while remaining:
        obj,end=decoder.raw_decode(remaining);claims.append(obj);remaining=remaining[end:].lstrip()
    ids={c['task']['id'] for c in claims};current=dict(tasks=[t for t in full['tasks'] if t['id'] in ids],mode='finish_current_cases_then_exit',full_resume_snapshot='deployment/gamma_priority_resume_GPU_20261117/full_tasks.json',resume_job=job)
    assert len(current['tasks'])==len(ids) and len(current['tasks'])>=6
    (transition/'draining_tasks.json').write_text(json.dumps(current,indent=2),encoding='utf-8')
    subprocess.run(['scp',str(transition/'draining_tasks.json'),'battery-server:'+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.draining.next.json'],check=True)
    remote('mv '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.draining.next.json '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.json')
    assert json.loads(remote('cat '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.json'))==current
    (queue/'tasks.json').write_bytes((transition/'full_tasks.json').read_bytes())
    report=dict(created_utc=datetime.now(timezone.utc).isoformat(),user_explicitly_selected_graceful_drain=True,old_array=196891,gamma_job=196733,resume_array=job,dependency='afterany:196891,after:196733',full_tasks=len(full['tasks']),current_claims=len(ids),full_queue_sha256=digest,frozen_worker_sha256=worker_digest,current_DFT_cancelled=False,running_worker_code_modified=False,active_queue_verified=True,resume_submission=submitted,resume_scheduler=dependency,dependency_documentation=['https://slurm.schedmd.com/sbatch.html','https://slurm.schedmd.com/job_array.html'])
    report_path.write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report))
if __name__=='__main__':main()
