import hashlib,json,subprocess
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
ROOT=Path(__file__).resolve().parents[1];REMOTE='<HPC_ROOT>/sei_inverse_design'
def main():
    out=ROOT/'results/continuous_monitor_20261116';queue=ROOT/'deployment/sei_continuous_GPU_20261116/tasks.json'
    remote_old=out/'remote_tasks_before_append.json'
    subprocess.run(['scp','battery-server:'+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.json',str(remote_old)],check=True)
    old=json.loads(remote_old.read_bytes());new=json.loads(queue.read_bytes());assert new['tasks'][:len(old['tasks'])]==old['tasks']
    extra=new['tasks'][len(old['tasks']):];assert len(extra)==4
    reference=next(t['id'] for t in extra if t['point']['label']=='base015')
    for task in extra:
        if task['point']['label']!='base015':task['depends_on']=reference
    queue.write_text(json.dumps(new,indent=2),encoding='utf-8')
    subprocess.run([str(ROOT/'.venv/Scripts/python.exe'),str(ROOT/'scripts/validate_continuous_GPU_inputs_20261116.py')],check=True,cwd=ROOT,stdout=subprocess.DEVNULL)
    package=ROOT/'deployment'/extra[0]['package']
    subprocess.run(['scp','-r',str(package),'battery-server:'+REMOTE+'/deployment/'],check=True)
    subprocess.run(['scp',str(queue),'battery-server:'+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.next.json'],check=True)
    subprocess.run(['ssh','battery-server','mv '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.next.json '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.json'],check=True)
    remote_after=out/'remote_tasks_after_append.json';subprocess.run(['scp','battery-server:'+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.json',str(remote_after)],check=True)
    assert remote_after.read_bytes()==queue.read_bytes()
    records=[]
    for path in out.glob('*/status.json'):
        row=json.loads(path.read_bytes());task=row['task'];cfg=json.loads((ROOT/'deployment'/task['package']/'manifest.json').read_bytes());material=cfg['materials'][task['index']]['case'];work=REMOTE+'/campaigns/'+task['package']+'/'+material+'/job_'+row['worker_job']
        dest=path.parent
        for filename in ('status.json','partial_result.json'):
            subprocess.run(['scp','battery-server:'+work+'/'+filename,str(dest/('scientific_'+filename))],check=True)
        status=json.loads((dest/'scientific_status.json').read_bytes());partial=json.loads((dest/'scientific_partial_result.json').read_bytes());last=partial['points'][-1]
        records.append(dict(material=material,worker=row['worker_job'],node=row['node'],stage=status['stage'],last_closed_point=last['label'],last_max_force_eV_A=last['max_force_eV_A'],last_max_stress_GPa=float(abs(np.array(last['stress_GPa'])).max()),scientific_admission=False))
    result=dict(checked_utc=datetime.now(timezone.utc).isoformat(),job=196891,internal_tasks=len(new['tasks']),added_tasks=extra,running=records,terminal_internal_tasks=0,unclaimed_internal_tasks=len(new['tasks'])-len(records),live_worker_mutation=False,remote_queue_exact_bytes_verified=True)
    (out/'monitor_and_append_receipt.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result))
if __name__=='__main__':main()
