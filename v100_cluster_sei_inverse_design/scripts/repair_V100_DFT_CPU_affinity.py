"""Infrastructure-only live affinity repair; no inputs, processes or GPU jobs restarted."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import json
import os
import time

ROOT=Path('<V100_SERVER_ROOT>/sei_inverse_design')
JOBS=[('Li2S_3x3x3_size_GPU_LF_v2_20261105',0),
    ('Li2S_frozen_path_convergence_GPU_v1_20261105',1),
    ('periodic_neutral_DFT_V100_v1_20261105',2)]
CPU_PLAN={0:{0,1,2,3},1:{4,5,6,7},2:{8,9,10,11}}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--monitor',action='store_true');args=parser.parse_args()
    allowed=os.sched_getaffinity(0)
    if any(not mask.issubset(allowed) for mask in CPU_PLAN.values()):raise ValueError('Host CPU allocation differs from verified V100 plan')
    approved=json.loads((ROOT/'runtime/periodic_DFT_approved.json').read_text());binary=Path(approved['binary'])
    log=ROOT/'queue/V100_DFT_affinity_live_repair_20261105.jsonl'
    snapshot=ROOT/'queue/V100_DFT_affinity_live_repair_20261105.status.json'
    while True:
        targets={};live_controllers=[]
        for job,gpu in JOBS:
            path=ROOT/'queue'/job/'status.json'
            if not path.exists():continue
            state=json.loads(path.read_text());controller=state['pid']
            if (Path('/proc')/str(controller)).exists():live_controllers.append(controller)
            targets[str(ROOT/'campaigns/dedicated_charged_endpoints_v1'/job)+'/']=(job,gpu,state.get('GPU_UUID'))
        changes=[];matched=[]
        for process in Path('/proc').iterdir():
            if not process.name.isdigit():continue
            try:
                if (process/'exe').resolve()!=binary:continue
                cwd=str((process/'cwd').resolve())+'/'
                match=next((data for prefix,data in targets.items() if cwd.startswith(prefix)),None)
                if match is None:continue
                job,gpu,uuid=match
                environment=dict(value.split(b'=',1) for value in (process/'environ').read_bytes().split(b'\0') if b'=' in value)
                if environment.get(b'CUDA_VISIBLE_DEVICES',b'').decode()!=uuid:raise ValueError('GPU UUID does not match project controller')
                mask=CPU_PLAN[gpu];pid=int(process.name);thread_changes=[]
                for thread in (process/'task').iterdir():
                    tid=int(thread.name)
                    try:
                        before=os.sched_getaffinity(tid)
                        if before!=mask:
                            os.sched_setaffinity(tid,mask)
                            thread_changes.append(dict(tid=tid,before=sorted(before),after=sorted(os.sched_getaffinity(tid))))
                    except ProcessLookupError:continue
                matched.append(dict(job=job,pid=pid,GPU=gpu,CPU_mask=sorted(mask)))
                if thread_changes:changes.append(dict(job=job,pid=pid,GPU=gpu,threads=thread_changes))
            except (FileNotFoundError,ProcessLookupError,PermissionError):continue
        now=datetime.now(timezone.utc).isoformat()
        report=dict(monitor_pid=os.getpid(),timestamp_utc=now,live_controllers=live_controllers,
            matched_VASP=matched,changed=changes,scientific_processes_restarted=False,
            scientific_inputs_changed=False,CPU_scientific_fallback=False)
        temporary=snapshot.with_suffix('.tmp');temporary.write_text(json.dumps(report,indent=2));temporary.replace(snapshot)
        if changes:
            with log.open('a') as stream:stream.write(json.dumps(report)+'\n')
        if not args.monitor or not live_controllers:
            print(json.dumps(report,indent=2));return
        time.sleep(10)


if __name__=='__main__':main()
