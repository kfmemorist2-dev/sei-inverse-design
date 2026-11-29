"""User-authorized cancellation, gated by live Slurm TRES and project path."""
from pathlib import Path
from datetime import datetime,timezone
import json
import re
import subprocess

ROOT=Path(__file__).resolve().parents[1]
TARGETS=['194746','194768_0','194768_1','194768_2','194768_3','194772_0','194772_1']

def main():
    records=[];cancel=[]
    for job in TARGETS:
        proc=subprocess.run(['ssh','-o','BatchMode=yes','battery-server',f'scontrol show job {job} -o'],capture_output=True,text=True)
        if proc.returncode:
            records.append(dict(job=job,observation=proc.stdout+proc.stderr,action='not_found_no_action'));continue
        text=proc.stdout
        fields={key:re.search(r'(?:^|\s)'+re.escape(key)+r'=(\S+)',text).group(1) for key in ['JobState','Partition','TRES','Command']}
        action='preserve'
        if fields['JobState'] in ['RUNNING','PENDING']:
            if fields['Partition']!='gpu' or 'gres/gpu' in fields['TRES'] or not fields['Command'].startswith('<HPC_ROOT>/sei_inverse_design/'):
                raise RuntimeError('Cancellation guard rejected '+job)
            cancel.append(job);action='cancel_GPU_partition_CPU_only'
        records.append(dict(job=job,fields=fields,live_scontrol=text,action=action))
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    dest=ROOT/'results'/('resource_migration_'+stamp);dest.mkdir()
    report=dict(user_authorization='Cancel main-server GPU-partition CPU-only jobs; preserve ordinary CPU and actual GPU jobs',
        records=records,source_data_deletion=False,cancelled_jobs=cancel)
    (dest/'before.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    if cancel:subprocess.run(['ssh','-o','BatchMode=yes','battery-server','scancel '+' '.join(cancel)],check=True)
    (dest/'submitted_cancellation.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(dict(evidence=str(dest),cancelled=cancel,actual_GPU_jobs_preserved=True,ordinary_CPU_jobs_preserved=True)))

if __name__=='__main__':main()
