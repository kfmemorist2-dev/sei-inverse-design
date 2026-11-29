"""Collect small metadata snapshots over SSH; large raw outputs stay on server."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import subprocess
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[1]
REMOTE='<HPC_ROOT>/sei_inverse_design/campaigns/bulk_pilot_v1'

def collect(entry):
    phase=entry['phase']; target=ROOT/'results/server_snapshots'/phase
    target.mkdir(parents=True,exist_ok=True)
    result=subprocess.run(['scp',f'battery-server:{REMOTE}/{phase}/*.json',str(target)],capture_output=True,text=True)
    status_path=target/'status.json'
    state=json.loads(status_path.read_text()) if status_path.exists() else {'stage':'no_snapshot_yet'}
    qa_path=target/'elastic_QA.json'
    qa=json.loads(qa_path.read_text()) if qa_path.exists() else None
    return dict(phase=phase,role=entry['role'],status=state,elastic_QA=qa,
                transfer_success=result.returncode==0,source_scope='independent_DFT_campaign')

if __name__=='__main__':
    manifest=json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())
    with ThreadPoolExecutor(max_workers=4) as pool: rows=list(pool.map(collect,manifest))
    registry=json.loads((ROOT/'config/job_registry.json').read_text())
    queue=subprocess.run(['ssh','-o','BatchMode=yes','battery-server',
        'squeue -r -u hpc_user -h -o "%i|%T|%j"'],capture_output=True,text=True)
    by_phase={row['phase']:row for row in rows}
    qa_parents=set(registry.get('elastic_QA_array_parents',[194714]))
    tracked_parents=set(registry['bulk_array_parents'])|qa_parents
    for row in rows:row['runtime_jobs']=[]
    if queue.returncode==0:
        for line in queue.stdout.splitlines():
            parts=line.strip().split('|')
            if len(parts)!=3:continue
            if '_' not in parts[0]:
                if parts[0].isdigit() and int(parts[0]) in registry.get('hybrid_mechanical_jobs',[]):
                    by_phase['AgF']['runtime_jobs'].append(dict(job_id=parts[0],state=parts[1],name=parts[2],
                        role='independent_HSE_mechanical_diagnostic_not_PBE_baseline'))
                continue
            parent,index=parts[0].split('_',1)
            if not parent.isdigit() or int(parent) not in tracked_parents or not index.isdigit():continue
            if int(index)>=len(manifest):continue
            by_phase[manifest[int(index)]['phase']]['runtime_jobs'].append(dict(job_id=parts[0],state=parts[1],name=parts[2],
                role='elastic_displacement_quality_check' if int(parent) in qa_parents else 'bulk_DFT'))
    for row in rows:
        pending=any(x['state']=='PENDING' for x in row['runtime_jobs'])
        row['execution_state']='retry_pending' if row['status']['stage']=='failed' and pending else (
            'running' if any(x['state']=='RUNNING' for x in row['runtime_jobs']) else
            'pending' if pending else 'no_live_registered_bulk_job' if queue.returncode==0 else 'queue_observation_unavailable')
    output=dict(collected_at_utc=datetime.now(timezone.utc).isoformat(),materials=rows,
                Slurm_queue_query_success=queue.returncode==0)
    (ROOT/'results/material_scorecard.json').write_text(json.dumps(output,indent=2),encoding='utf-8')
    print('\n'.join(x['phase']+': '+x['execution_state']+'; scientific stage='+x['status']['stage'] for x in rows))
