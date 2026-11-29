"""Read-only scheduler/public-sidecar snapshot after restoring continuous claiming."""
import json,subprocess,hashlib
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];REMOTE='<HPC_ROOT>/sei_inverse_design'
def remote(cmd):return subprocess.check_output(['ssh','battery-server',cmd],text=True)
def main():
    out=ROOT/'results/GPU_resumed_state_20261117';out.mkdir(exist_ok=True)
    queue=remote('cat '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.json').encode()
    local=(ROOT/'deployment/sei_continuous_GPU_20261116/tasks.json').read_bytes()
    assert json.loads(queue)==json.loads(local) and len(json.loads(queue)['tasks'])==535
    raw=remote('cat '+REMOTE+'/campaigns/sei_continuous_GPU_20261116/*/status.json')
    remaining=raw.lstrip();decoder=json.JSONDecoder();states=[]
    while remaining:
        row,end=decoder.raw_decode(remaining);states.append(row);remaining=remaining[end:].lstrip()
    (out/'claim_statuses.json').write_text(json.dumps(states,indent=2),encoding='utf-8')
    scheduler=remote("squeue -u hpc_user -p gpu -o '%.20i %.26j %.9T %.10M %R'")
    (out/'scheduler.txt').write_text(scheduler,encoding='utf-8')
    gamma=json.loads(remote('cat '+REMOTE+'/campaigns/gamma_Li3PO4_initial_endpoint_relax_GPU_v1/job_196943/status.json'))
    backend=json.loads(remote('cat '+REMOTE+'/campaigns/gamma_Li3PO4_initial_endpoint_relax_GPU_v1/job_196943/relax_chunk_01/GPU_backend.json'))
    assert backend['Slurm_job_id']=='196943' and len(backend['CUDA_VISIBLE_DEVICES'].split(','))==2 and not backend['CPU_fallback_allowed']
    report=dict(checked_utc=datetime.now(timezone.utc).isoformat(),active_queue_matches_local=True,
        queue_tasks=535,queue_sha256=hashlib.sha256(local).hexdigest(),gamma_job=196943,
        gamma_state=gamma,gamma_first_call_GPU_backend=backend,
        claims=[dict(task=r['task']['id'],stage=r['stage'],worker=r['worker_job'],node=r['node'],finished=r.get('finished_utc'),scientific_stage=r.get('scientific_worker_status',{}).get('stage')) for r in states],
        all_SEI_properties_completed=False,all_SEI_properties_submitted=False,
        remaining=['raw-audit completed outputs and cause-specific interrupted recovery','elastic precision and anisotropy','stable defect endpoints, size controls, hopping network','vibrational prefactors, carrier concentration and absolute conductivity','electronic gap/DOS and SOC/HSE controls where justified','full phonons','consistent competing-phase/Li-contact energetics','cleavage and fracture models','binary/ternary interface topology and connected transport'])
    (out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report))
if __name__=='__main__':main()
