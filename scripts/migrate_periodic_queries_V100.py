"""Hold only still-pending source tasks, verify copies, then launch/finalize migration."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import hashlib
import json
import re
import subprocess
import time

ROOT=Path(__file__).resolve().parents[1]
MAIN='<HPC_ROOT>/sei_inverse_design'
VROOT='<V100_ROOT>/sei_inverse_design'
VSSH=['ssh','-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes','compute@<GPU_NODE_V100>']
SOURCE='194820';JOB='periodic_neutral_DFT_V100_v1_20261105'


def run(command):return subprocess.check_output(command,text=True)
def main_command(command):return run(['ssh','-o','BatchMode=yes','battery-server',command])
def source_states():
    output=main_command('squeue -h --array -j '+SOURCE+' -o "%i|%T|%r"')
    return [dict(zip(['job','state','reason'],line.strip().split('|'))) for line in output.splitlines() if line.strip()]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['prepare','finalize']);args=parser.parse_args()
    out=ROOT/'results/migration_audits/periodic_queries_V100_v1';out.mkdir(parents=True,exist_ok=True)
    package=ROOT/'deployment/periodic_neutral_DFT_dedicated_v1';manifest=json.loads((package/'manifest.json').read_text())
    if args.mode=='prepare':
        if (out/'source_pending_hold_verified.json').exists():raise ValueError('Migration was already prepared; inspect live state')
        before=source_states()
        wanted={SOURCE+'_'+str(i) for i in range(3)}
        if {r['job'] for r in before}!=wanted or any(r['state']!='PENDING' for r in before):
            raise ValueError('Source tasks are no longer all pending; no task was cancelled')
        main_command('scontrol hold '+SOURCE)
        held=source_states()
        if {r['job'] for r in held}!=wanted or any(r['state']!='PENDING' or r['reason']!='JobHeldUser' for r in held):
            main_command('scontrol release '+SOURCE);raise ValueError('Concurrent source start detected; hold released without migration')
        checks=[]
        for record in manifest['records']:
            folder=out/'source_input_readback'/record['folder'];folder.mkdir(parents=True)
            for name,digest in record['source_input_sha256'].items():
                remote='battery-server:'+MAIN+'/campaigns/periodic_neutral_DFT_query_v1/'+record['folder']+'/'+name
                subprocess.run(['scp',remote,str(folder/name)],check=True)
                if sha(folder/name)!=digest:raise ValueError('Actual main-server input differs; source remains held for inspection')
                checks.append(dict(case=record['endpoint'],file=name,sha256=digest))
        claim=dict(source_array=SOURCE,source_before=before,source_held=held,
            all_source_tasks_pending_and_held=True,source_inputs_read_back_and_verified=checks,
            package_manifest_sha256=sha(package/'manifest.json'),created_utc=datetime.now(timezone.utc).isoformat(),
            destination_JOB=JOB,destination_host='<GPU_NODE_V100>',running_or_completed_source_tasks_cancelled=False)
        path=out/'source_pending_hold_verified.json';path.write_text(json.dumps(claim,indent=2))
        subprocess.run(['scp','-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes',str(path),
            'compute@<GPU_NODE_V100>:'+VROOT+'/deployment/periodic_neutral_DFT_dedicated_v1/source_pending_hold_verified.json'],check=True)
        run(VSSH+['bash '+VROOT+'/scripts/launch_periodic_DFT_V100_v1.sh'])
        print('Three source tasks held and exact inputs verified; dedicated queue launched, source not cancelled yet')
    else:
        state=json.loads(run(VSSH+['cat '+VROOT+'/queue/'+JOB+'/status.json']))
        pid=state['pid']
        if not isinstance(pid,int) or pid<1:raise ValueError('Invalid target PID')
        stage=state.get('stage','')
        if not (stage.startswith('actual_GPU_static_periodic') or stage.startswith('complete_')):
            raise ValueError('Target has not passed runtime/input/GPU gates; source remains held')
        if not stage.startswith('complete_'):run(VSSH+['ps -p '+str(pid)+' -o pid=,comm='])
        held=source_states()
        if len(held)!=3 or any(r['state']!='PENDING' or r['reason']!='JobHeldUser' for r in held):
            raise ValueError('Source hold changed; no cancellation performed')
        cancelled=main_command('scancel '+SOURCE)
        after=main_command('sacct -j '+SOURCE+' --format=JobID,State,ExitCode -n')
        report=dict(source_array=SOURCE,destination_job=JOB,destination_state=state,
            source_final_accounting=after,cancelled_only_held_pending_tasks=True,
            created_utc=datetime.now(timezone.utc).isoformat())
        (out/'migration_finalized.json').write_text(json.dumps(report,indent=2))
        print(json.dumps(report,indent=2))


if __name__=='__main__':main()
