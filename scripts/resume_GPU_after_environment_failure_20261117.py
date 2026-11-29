"""Repair gamma launch environment and release the previously drained GPU queue."""
import hashlib,json,subprocess
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
REMOTE='<HPC_ROOT>/sei_inverse_design'
def remote(cmd):return subprocess.check_output(['ssh','battery-server',cmd],text=True)
def main():
    output=ROOT/'results/GPU_resume_environment_repair_20261117.json'
    if output.exists():raise FileExistsError('Inspect existing receipt before any resubmission')
    transition=ROOT/'deployment/gamma_priority_resume_GPU_20261117'
    original=json.loads((ROOT/'results/gamma_priority_drain_resume_20261117.json').read_bytes())
    for filename,key in [('full_tasks.json','full_queue_sha256'),('worker.py','frozen_worker_sha256')]:
        assert hashlib.sha256((transition/filename).read_bytes()).hexdigest()==original[key]
        assert remote('cat '+REMOTE+'/deployment/gamma_priority_resume_GPU_20261117/'+filename).encode().replace(b'\r\n',b'\n')==(transition/filename).read_bytes().replace(b'\r\n',b'\n')
    scheduler=remote('sacct -j 196733,196891 -X -n -P -o JobID,State,ExitCode,NodeList')
    assert '196733|FAILED|1:0|' in scheduler
    log=remote('cat '+REMOTE+'/logs/gamma_Li3PO4_charged_capacity_main_196733.log')
    assert "ModuleNotFoundError: No module named 'pymatgen'" in log
    live=remote('scontrol show job 196927 -o');assert 'JobState=PENDING' in live
    folder=ROOT/'deployment/gamma_environment_recovery_20261117';folder.mkdir(exist_ok=True)
    batch=f'''#!/bin/bash
#SBATCH --job-name=sei_gamma_env_repair
#SBATCH --partition=gpu
#SBATCH --gres=gpu:2
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=2
#SBATCH --nice=0
#SBATCH --no-requeue
#SBATCH --output={REMOTE}/logs/gamma_environment_recovery_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL={REMOTE}/runtime/VASP_GPU_approved.json
exec {REMOTE}/runtime/chunked_recovery_env_v3/bin/python {REMOTE}/deployment/gamma_Li3PO4_initial_endpoint_relax_GPU_v1/run_endpoint.py
'''
    path=folder/'run.sbatch';path.write_text(batch,encoding='utf-8',newline='\n')
    subprocess.run(['scp','-r',str(folder),'battery-server:'+REMOTE+'/deployment/'],check=True)
    remote('bash -n '+REMOTE+'/deployment/gamma_environment_recovery_20261117/run.sbatch')
    submitted=remote('sbatch '+REMOTE+'/deployment/gamma_environment_recovery_20261117/run.sbatch').strip()
    job=int(submitted.split()[-1])
    # Persist immediately so a later controller/network error cannot duplicate this job.
    report=dict(created_utc=datetime.now(timezone.utc).isoformat(),gamma_recovery_job=job,prior_gamma_job=196733,
        failure_log=log,scheduler_before=scheduler,queue_tasks=535,resume_array=196927,
        scientific_inputs_changed=False,scientific_admission=False,existing_jobs_cancelled=False,
        environment='runtime/chunked_recovery_env_v3/bin/python',submission=submitted)
    output.write_text(json.dumps(report,indent=2),encoding='utf-8')
    archive=remote(f'sbatch --parsable --partition=gpu --gres=gpu:1 --nodes=1 --ntasks=1 --cpus-per-task=1 --dependency=afterany:{job} --job-name=sei_gamma_raw_archive --output={REMOTE}/logs/gamma_recovery_archive_%j.log --wrap="/usr/bin/python3 {REMOTE}/scripts/archive_gamma_endpoint_relax_v1.py {job}"').strip()
    report['archive_job']=int(archive.split(';')[0]);output.write_text(json.dumps(report,indent=2),encoding='utf-8')
    remote(f'scontrol update JobId=196927 Dependency=after:{job}')
    report['resume_dependency_after_update']=remote('scontrol show job 196927 -o')
    report['gamma_after_submission']=remote(f'scontrol show job {job} -o')
    report['reason']='User resumed continuous submission; gamma gets two GPUs first, existing workers retain atomic claims; no wait for old array completion.'
    output.write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report))
if __name__=='__main__':main()
