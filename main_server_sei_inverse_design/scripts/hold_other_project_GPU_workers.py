"""User-authorized, checkpoint-gated resource preemption in a Slurm control job.

Preserves the original batch submissions with requeuehold; never releases them.
Only the four explicitly identified external-project array tasks are eligible.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import re
import subprocess
from inspect_source_GPU_restart_state import ROOT, SOURCE, JOBS


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def eligible(capture):
    job=capture['job'];case=capture['case']
    if job['requested_job'] not in JOBS:raise ValueError('Not an authorized source task')
    raw=subprocess.check_output(['scontrol','show','job',job['requested_job'],'-o'],text=True)
    values=dict(re.findall(r'(?:^|\s)([A-Za-z][A-Za-z0-9/]*)=([^\s]+)',raw))
    expected=str(SOURCE/'05_jobs/source_pulse_explore_workers.sbatch')
    if values.get('Command')!=expected or values.get('JobId')!=job['actual_job'] or values.get('JobState')!='RUNNING':
        raise ValueError('Live source task identity/state changed')
    # Compute nodes may display the numeric UID as the username when their
    # name-service lookup is unavailable; require the actual authorized UID.
    owner=values.get('UserId','')
    owner_uid=re.search(r'\((\d+)\)$',owner)
    if not owner_uid or int(owner_uid[1])!=1077 or os.getuid()!=1077:
        raise ValueError('Unexpected owner: '+owner)
    # If a worker finished its chunk or changed cases since capture, defer it
    # rather than holding a different scientific state than the saved one.
    for item in capture['files']:
        if Path(item['source']).name in ['owner.json','in.lammps','progress.json']:
            if sha(Path(item['source']))!=item['sha256']:raise ValueError('Active case advanced; new capture required')
    return raw


def main():
    p=argparse.ArgumentParser();p.add_argument('--capture-job',required=True)
    p.add_argument('--archive-sha256',required=True)
    p.add_argument('--verified-backup-checkpoint',required=True);args=p.parse_args()
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm control allocation required')
    if not re.fullmatch(r'checkpoint_\d{8}T\d{6}Z.zip',args.verified_backup_checkpoint):raise ValueError('Invalid backup receipt name')
    folder=ROOT/'campaigns/resource_restart_inspection_v1'/('job_'+args.capture_job)
    if sha(folder/'recovery_capture.zip')!=args.archive_sha256:raise ValueError('Recovery archive fingerprint differs')
    report=json.loads((folder/'recovery_capture.json').read_text())
    if not report['ready_for_review'] or len(report['captures'])!=4:raise ValueError('Incomplete binary recovery capture')
    out=ROOT/'campaigns/resource_priority_preemption_v1'/('job_'+os.environ['SLURM_JOB_ID'])
    out.mkdir(parents=True,exist_ok=False)
    receipt=dict(control_job=os.environ['SLURM_JOB_ID'],capture_job=args.capture_job,
        capture_archive_sha256=args.archive_sha256,verified_off_machine_backup=args.verified_backup_checkpoint,
        authority='User explicitly prioritized this project and authorized stopping other main-server GPU/CPU tasks.',
        method='scontrol requeuehold: stop and retain held original batch submission; never auto-resume',
        source_files_modified=False,project_scientific_jobs_touched=False,actions=[])
    for capture in report['captures']:
        row=dict(job=capture['job']['requested_job'])
        try:
            before=eligible(capture)
            for item in capture['files']:
                if sha(Path(item['copy']))!=item['sha256']:raise ValueError('Saved recovery file changed')
            result=subprocess.run(['scontrol','requeuehold',row['job']],capture_output=True,text=True)
            row.update(command_returncode=result.returncode,stdout=result.stdout,stderr=result.stderr,
                       before=before,action='requeuehold_requested' if result.returncode==0 else 'scheduler_rejected')
            row['after']=subprocess.check_output(['scontrol','show','job',row['job'],'-o'],text=True)
        except Exception as exc:row.update(action='deferred_without_mutation',reason=str(exc))
        receipt['actions'].append(row)
        (out/'receipt.json').write_text(json.dumps(receipt,indent=2))
    print(json.dumps(dict(receipt=str(out/'receipt.json'),actions=[{k:v for k,v in r.items() if k in ['job','action','reason','command_returncode','stderr']} for r in receipt['actions']])))


if __name__=='__main__':main()
