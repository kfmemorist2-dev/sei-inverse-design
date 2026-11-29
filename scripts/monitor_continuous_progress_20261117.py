import json,subprocess
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
ROOT=Path(__file__).resolve().parents[1];REMOTE='<HPC_ROOT>/sei_inverse_design'
def main():
    dest=ROOT/'results/continuous_progress_20261117';dest.mkdir(exist_ok=True);records=[]
    for previous in (ROOT/'results/continuous_monitor_20261116').glob('*/status.json'):
        old=json.loads(previous.read_bytes());task=old['task'];cfg=json.loads((ROOT/'deployment'/task['package']/'manifest.json').read_bytes());case=cfg['materials'][task['index']]['case']
        out=dest/task['id'];out.mkdir(exist_ok=True);work=REMOTE+'/campaigns/'+task['package']+'/'+case+'/job_'+old['worker_job']
        for name in ('status.json','partial_result.json'):
            subprocess.run(['scp','battery-server:'+work+'/'+name,str(out/name)],check=True)
        state=json.loads((out/'status.json').read_bytes());points=json.loads((out/'partial_result.json').read_bytes())['points'];last=points[-1]
        prior=json.loads((previous.parent/'scientific_partial_result.json').read_bytes())['points'][-1]
        records.append(dict(case=case,task=task['id'],job=old['worker_job'],stage=state['stage'],prior_closed=prior['label'],latest_closed=last['label'],previous_force=prior['max_force_eV_A'],latest_force=last['max_force_eV_A'],latest_stress_GPa=float(abs(np.array(last['stress_GPa'])).max()),recent=[dict(label=p['label'],force=p['max_force_eV_A'],stress=float(abs(np.array(p['stress_GPa'])).max()),ionic_steps=p['ionic_steps']) for p in points[-5:]],scientific_admission=False))
    snapshot=subprocess.check_output(['ssh','battery-server','squeue -j 196891,196733 -h -o "%i|%T|%M|%R"'],text=True)
    (dest/'scheduler.txt').write_text(snapshot,encoding='utf-8');report=dict(checked_utc=datetime.now(timezone.utc).isoformat(),records=records)
    (dest/'progress_comparison.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report))
if __name__=='__main__':main()
