"""Slurm-attached metadata guard for one existing GPU job; never launches DFT."""
from pathlib import Path
from datetime import datetime,timezone
import json,os,re,socket,time
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
WORK=ROOT/'campaigns/crystal_level1_GPU_v1/Li2SO4_COD1010467/job_195006'

def main():
    if os.getenv('SLURM_JOB_ID')!='195006' or not os.getenv('SLURM_STEP_ID'):raise RuntimeError('Attach only to the actual source Slurm allocation')
    binary=Path(json.loads((ROOT/'runtime/VASP_GPU_approved.json').read_bytes())['binary']).resolve()
    out=WORK/'memory_guard_v1';out.mkdir(exist_ok=False)
    (out/'executed_guard.py').write_bytes(Path(__file__).read_bytes())
    def save(v):
        p=out/'status.json';tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(v,indent=2));tmp.replace(p)
    with (out/'observations.jsonl').open('x') as stream:
        while True:
            try:source=json.loads((WORK/'status.json').read_bytes())
            except (OSError,json.JSONDecodeError):time.sleep(10);continue
            stage=source['stage'];available=int(re.search(r'^MemAvailable:\s*([0-9]+)',Path('/proc/meminfo').read_text(),re.M)[1]);matches=[]
            if stage in ['actual_GPU_relax1','actual_GPU_relax2']:
                leaf=WORK/stage[len('actual_GPU_'):]
                for proc in Path('/proc').iterdir():
                    if not proc.name.isdigit():continue
                    try:
                        if proc.stat().st_uid!=os.getuid() or (proc/'cwd').resolve()!=leaf.resolve() or (proc/'exe').resolve()!=binary:continue
                        m=re.search(r'^VmRSS:\s*([0-9]+)',(proc/'status').read_text(),re.M)
                        if m:matches.append(dict(pid=int(proc.name),RSS_KiB=int(m[1])))
                    except (OSError,ValueError):continue
                resident=sum(v['RSS_KiB'] for v in matches)
                stop=leaf/'STOPCAR';action=None
                if matches and (resident>=32*1024*1024 or available<=8*1024*1024) and not stop.exists():
                    # Exclusive creation preserves any existing stop policy.
                    with stop.open('xb') as f:f.write(b'LSTOP = .TRUE.\n')
                    action=dict(file=str(stop),cause='source_RSS_ge32GiB_or_host_available_le8GiB',LSTOP_at_next_ionic_step=True,SCF_or_force_gate_waived=False)
            else:resident=0;action=None
            row=dict(utc=datetime.now(timezone.utc).isoformat(),source_job=195006,Slurm_step=os.environ['SLURM_STEP_ID'],hostname=socket.gethostname(),source_stage=stage,available_memory_KiB=available,matching_source_VASP=matches,source_VASP_RSS_KiB=resident,action=action,DFT_launched_by_guard=False)
            stream.write(json.dumps(row)+'\n');stream.flush();save(row)
            if stage.startswith('closed_') or stage in ['failed_requires_review','parent_requires_further_relaxation','requires_more_cutoff_convergence','requires_more_kpoint_convergence']:
                save(dict(**row,guard_finished=True));return
            time.sleep(10)

if __name__=='__main__':main()
