"""Metadata-only watcher; launches one GPU relaxation only after actual curvature validation."""
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys
import time
ROOT=Path('<V100_SERVER_ROOT>/sei_inverse_design')
SOURCE='alpha_Li3N_softmode_precision_V100_v1_20261106'
TARGET='alpha_Li3N_buckling_ionic_relax_V100_v1_20261106'
HELPER=ROOT/'deployment/alpha_softmode_followup_v1'

def main():
    out=ROOT/'queue/alpha_softmode_followup_watcher_v1';out.mkdir(exist_ok=False)
    (out/'executed_watcher.py').write_bytes(Path(__file__).read_bytes())
    def save(name,obj):
        p=out/name;tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(obj,indent=2,allow_nan=False));tmp.replace(p)
    for name,digest in json.loads((HELPER/'manifest.json').read_text())['files'].items():
        if hashlib.sha256((HELPER/name).read_bytes()).hexdigest()!=digest:raise ValueError('Frozen helper differs')
    sys.path.insert(0,str(HELPER));sys.path.insert(1,str(ROOT/'scripts'))
    from audit_softmode_precision_job import audit_job
    source=ROOT/'queue'/SOURCE
    while not (source/'result.json').exists():
        state=json.loads((source/'status.json').read_text())
        if state['stage']=='failed':
            save('status.json',dict(stage='source_failed_requires_review',source_status=state));return
        try:
            cmdline=Path('/proc')/str(state['pid'])/'cmdline'
            if SOURCE.encode() not in cmdline.read_bytes():raise ProcessLookupError('Source process identity no longer present')
        except (FileNotFoundError,ProcessLookupError):
            save('status.json',dict(stage='source_process_missing_requires_review',source_status=state));return
        save('status.json',dict(stage='waiting_for_twelve_closed_source_calls',pid=os.getpid(),source_stage=state['stage']))
        time.sleep(30)
    report=audit_job(ROOT,SOURCE)
    (source/'curvature_analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    save('curvature_analysis.json',report)
    if not report['precision_curvature_accepted']:
        save('status.json',dict(stage='precision_curvature_failed_requires_review',GPU_relaxation_submitted=False));return
    if (ROOT/'queue'/TARGET).exists():raise ValueError('Never duplicate existing scientific target')
    alias=ROOT/'scripts/queue_alpha_buckling_ionic_relax_v1.py'
    with (ROOT/'queue'/f'{TARGET}.launcher.log').open('x') as stream:
        child=subprocess.Popen([sys.executable,str(alias),'--project',str(ROOT),'--job',TARGET,'--package','alpha_Li3N_buckling_ionic_relax_v1',
            '--gpu','0','--host-kind','v100'],stdout=stream,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True)
    save('status.json',dict(stage='precision_passed_conditional_GPU_relaxation_submitted',pid=os.getpid(),target_job=TARGET,target_controller_pid=child.pid,
        relaxed_phase_admitted=False,full_cell_or_phonon_stability_verified=False))

if __name__=='__main__':main()
