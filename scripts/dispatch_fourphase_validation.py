"""Wait on this exact training PID, freeze its completed weights, queue GPU checks."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True)
    p.add_argument('--training-job',required=True);p.add_argument('--training-pid',type=int,required=True)
    p.add_argument('--gpu',type=int,required=True);args=p.parse_args();root=args.project
    out=root/'queue/fourphase_validation_dispatch_v2_20261105';out.mkdir(exist_ok=False)
    source=root/'queue'/args.training_job
    state=dict(pid=os.getpid(),stage='waiting_for_exact_live_training',training_job=args.training_job,
        training_pid=args.training_pid,created_utc=datetime.now(timezone.utc).isoformat())
    def update(**fields):
        state.update(fields);temp=out/'status.json.tmp';temp.write_text(json.dumps(state,indent=2));temp.replace(out/'status.json')
    update()
    try:
        while True:
            status=json.loads((source/'status.json').read_text())
            if status['stage']=='complete':break
            if status['stage']=='failed':raise RuntimeError('Training ended with failure: '+status.get('error',''))
            proc=Path('/proc')/str(args.training_pid)
            try:command=(proc/'cmdline').read_bytes().decode(errors='replace')
            except FileNotFoundError:
                # Re-read completion after the process-liveness observation.
                status=json.loads((source/'status.json').read_text())
                if status['stage']=='complete':break
                raise RuntimeError('Training process disappeared without a completed result; do not restart automatically')
            if args.training_job not in command:raise RuntimeError('Training PID identity changed')
            time.sleep(30)
        result=json.loads((source/'result.json').read_text());candidate=Path(result['candidate'])
        if sha(candidate)!=result['candidate_sha256']:raise ValueError('Completed candidate digest changed')
        package=root/'deployment/fourphase_candidate_v2';package.mkdir(exist_ok=False)
        shutil.copy2(candidate,package/'candidate.pth');shutil.copy2(source/'provenance.json',package/'provenance.json')
        manifest=dict(models={'fourphase_candidate':'candidate.pth'},
            files={p.name:sha(p) for p in package.iterdir() if p.is_file()},
            train_phases=result['training_manifest']['train_phases'],
            heldout_chemistries=result['training_manifest']['heldout_chemistries'],
            scientific_scope='Fourphase 165 neutral bulk frames, all Ag and all interfaces held out; validation pending',
            training_job=args.training_job,production_MD_admitted=False)
        (package/'manifest.json').write_text(json.dumps(manifest,indent=2))
        update(stage='GPU_zero_pressure_elastic_validation',candidate_sha256=result['candidate_sha256'])
        command=[sys.executable,str(root/'scripts/queue_zero_pressure_elastic.py'),
            '--project',str(root),'--job','fourphase_zeroP_v2_20261105','--host-kind','v100',
            '--gpu',str(args.gpu),'--model','fourphase_candidate','--model-package','fourphase_candidate_v2']
        with (out/'zeroP.stdout').open('w') as stream:subprocess.run(command,stdout=stream,stderr=subprocess.STDOUT,check=True)
        update(stage='GPU_interface_family_validation')
        command=[sys.executable,str(root/'scripts/queue_GPU_validation_and_training.py'),
            '--project',str(root),'--job','fourphase_interface_validation_v2_20261105','--host-kind','v100',
            '--gpu',str(args.gpu),'--task','interface-validation','--model-package','fourphase_candidate_v2']
        with (out/'interface.stdout').open('w') as stream:subprocess.run(command,stdout=stream,stderr=subprocess.STDOUT,check=True)
        update(stage='complete',finished_utc=datetime.now(timezone.utc).isoformat(),production_MD_admitted=False)
    except Exception as exc:update(stage='failed',error=str(exc));raise


if __name__=='__main__':main()
