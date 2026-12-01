"""Slurm infrastructure only: inspect preemption recoverability, without stopping jobs."""
from pathlib import Path
import hashlib
import json
import os
import re
import subprocess

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
SOURCE=Path('<MAIN_SERVER_ROOT>/sei_field_programming/reproducibility/13_third_system/lifsi_dol_liu2021')
JOBS=['193649_0','193649_1','193694_2','193694_3']


def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm control allocation required')
    out=ROOT/'campaigns/resource_restart_inspection_v1'/('job_'+os.environ['SLURM_JOB_ID'])
    out.mkdir(parents=True,exist_ok=False)
    rows=[]
    for job in JOBS:
        text=subprocess.check_output(['scontrol','show','job',job,'-o'],text=True)
        values=dict(re.findall(r'(?:^|\s)([A-Za-z][A-Za-z0-9/]*)=([^\s]+)',text))
        if not values.get('Command','').startswith(str(SOURCE/'05_jobs/source_pulse_explore_workers.sbatch')):
            raise ValueError('Unexpected source job identity')
        actual=values['JobId'];owners=[]
        for path in (SOURCE/'08_results/source_pulse_exploratory_20261030/claims').glob('*/owner.json'):
            if str(json.loads(path.read_text())['job'])==actual:owners.append(path)
        cases=[];protocols=json.loads((SOURCE/'08_results/source_pulse_exploratory_20261030/protocols.json').read_text())
        for owner in owners:
            match=re.fullmatch(r'p(\d+)_rep(\d+)',owner.parent.name)
            if not match:raise ValueError('Unexpected claim name')
            protocol=next(p for p in protocols if int(p['index'])==int(match[1]))
            case=SOURCE/'06_runs/source_pulse_exploratory_20261030'/protocol['name']/('rep'+match[2])
            if SOURCE.resolve() not in case.resolve().parents:raise ValueError('Case escapes source workspace')
            runs=sorted([p for p in case.glob('to_*') if re.fullmatch(r'to_\d+',p.name)],key=lambda p:int(p.name[3:]))
            if not runs:continue
            run=runs[-1];inputfile=run/'in.lammps';inp=inputfile.read_text()
            restarts=sorted([p for p in run.glob('restart.*') if p.name.split('.')[-1].isdigit()],key=lambda p:int(p.name.split('.')[-1]))
            candidates=[dict(file=str(p),step=int(p.name.split('.')[-1]),bytes=p.stat().st_size,mtime=p.stat().st_mtime) for p in restarts[-3:]]
            progress=case/'progress.json'
            cases.append(dict(claim=str(owner),claim_contents=json.loads(owner.read_text()),run_directory=str(run),
                input_sha256=hashlib.sha256(inputfile.read_bytes()).hexdigest(),
                restart_commands=[line for line in inp.splitlines() if re.match(r'^\s*(restart|write_restart|read_restart|run)\s',line)],
                periodic_restart_candidates=candidates,progress=json.loads(progress.read_text()) if progress.exists() else None,
                periodic_restart_binary_readback_verified=False))
        rows.append(dict(requested_job=job,actual_job=actual,state=values.get('JobState'),node=values.get('NodeList'),
            command=values['Command'],claims_found=len(owners),cases=cases))
    report=dict(control_job=os.environ['SLURM_JOB_ID'],source_project=str(SOURCE),jobs=rows,
        no_jobs_stopped=True,no_source_files_modified=True,
        note='Metadata inspection only; a stable restart copy and recovery plan must precede any user-authorized preemption')
    (out/'inspection.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))


if __name__=='__main__':main()
