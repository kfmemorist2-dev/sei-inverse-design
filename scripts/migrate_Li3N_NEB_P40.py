"""Exact audited endpoint readback and pending-only Slurm-to-P40 migration."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import hashlib
import json
import subprocess

ROOT=Path(__file__).resolve().parents[1]
P40='<P40_ROOT>/sei_inverse_design';JOB='Li3N_basal_NEB_P40_v1_20261105';SOURCE='194826'


def command(host,text):return subprocess.check_output(['ssh','-o','BatchMode=yes',host,text],text=True)
def source_state():
    text=command('battery-server','squeue -h -j '+SOURCE+' -o "%i|%T|%r"')
    return [dict(zip(['job','state','reason'],line.strip().split('|'))) for line in text.splitlines() if line.strip()]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['prepare','finalize']);args=p.parse_args()
    package=ROOT/'deployment/Li3N_charged_NEB_P40_v1';manifest=json.loads((package/'manifest.json').read_text())
    out=ROOT/'results/migration_audits/Li3N_NEB_P40_v1';out.mkdir(parents=True,exist_ok=True)
    if args.mode=='prepare':
        if (out/'source_pending_hold_verified.json').exists():raise ValueError('Migration already prepared; inspect target PID')
        command('aiuser@<GPU_NODE_P40>','test -e '+P40+'/runtime/private_PAW_supplement_v1/manifest.json')
        before=source_state()
        if len(before)!=1 or before[0]['job']!=SOURCE or before[0]['state']!='PENDING':raise ValueError('Source is not pending')
        command('battery-server','scontrol hold '+SOURCE);held=source_state()
        if len(held)!=1 or held[0]['state']!='PENDING' or held[0]['reason']!='JobHeldUser':
            command('battery-server','scontrol release '+SOURCE);raise ValueError('Source started concurrently; migration aborted without cancellation')
        checks=[]
        for name,digest in manifest['files'].items():
            path=out/'source_readback'/name;path.parent.mkdir(parents=True,exist_ok=True)
            subprocess.run(['scp','battery-server:'+manifest['source_main_pair_directory']+'/'+name,str(path)],check=True)
            if sha(path)!=digest:raise ValueError('Actual main endpoint audit/input differs; source remains held')
            checks.append(dict(file=name,sha256=digest))
        claim=dict(source_job=SOURCE,source_before=before,source_held=held,source_pending_held=True,
            exact_source_files_verified=checks,manifest_sha256=sha(package/'manifest.json'),
            created_utc=datetime.now(timezone.utc).isoformat(),destination_job=JOB)
        path=out/'source_pending_hold_verified.json';path.write_text(json.dumps(claim,indent=2))
        subprocess.run(['scp',str(path),'aiuser@<GPU_NODE_P40>:'+P40+'/deployment/Li3N_charged_NEB_P40_v1/source_pending_hold_verified.json'],check=True)
        command('aiuser@<GPU_NODE_P40>','bash '+P40+'/scripts/launch_P40_Li3N_NEB_v1.sh')
        print('Li3N source held; exact endpoint files verified; P40 GPU queue launched')
    else:
        state=json.loads(command('aiuser@<GPU_NODE_P40>','cat '+P40+'/queue/'+JOB+'/status.json'))
        if state['stage'] not in ['NEB_precondition','CI_NEB','CI_NEB_complete','CI_NEB_needs_continuation']:
            raise ValueError('Destination has not passed scientific and GPU preflight gates')
        if state['stage'] in ['NEB_precondition','CI_NEB']:
            command('aiuser@<GPU_NODE_P40>','ps -p '+str(int(state['pid']))+' -o pid=,comm=')
        held=source_state()
        if len(held)!=1 or held[0]['state']!='PENDING' or held[0]['reason']!='JobHeldUser':raise ValueError('Source hold changed; no cancellation performed')
        command('battery-server','scancel '+SOURCE)
        report=dict(source_job=SOURCE,destination_state=state,only_held_pending_source_cancelled=True,
            source_final_accounting=command('battery-server','sacct -j '+SOURCE+' --format=JobID,State,ExitCode -n'),
            created_utc=datetime.now(timezone.utc).isoformat())
        (out/'migration_finalized.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))


if __name__=='__main__':main()
