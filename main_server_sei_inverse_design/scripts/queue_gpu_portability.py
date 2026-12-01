"""GPU-only fixed-model portability task; no CPU scientific fallback."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import fcntl
import hashlib
import json
import os
import socket
import subprocess
import sys
import time

def main():
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True);p.add_argument('--job',required=True)
    p.add_argument('--host-kind',choices=['slurm','v100','p40'],required=True);p.add_argument('--gpu',type=int,default=0)
    args=p.parse_args();root=args.project
    if args.host_kind=='slurm' and not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm GPU allocation required')
    out=root/'queue'/args.job;out.mkdir(parents=True,exist_ok=False)
    source=Path(__file__).read_bytes();(out/'executed_script.py').write_bytes(source)
    state=dict(pid=os.getpid(),hostname=socket.gethostname(),job=args.job,stage='waiting_for_GPU_lock',
        device='cuda:0',physical_gpu=args.gpu,script_sha256=hashlib.sha256(source).hexdigest(),
        created_utc=datetime.now(timezone.utc).isoformat(),CPU_scientific_fallback=False,production_MD_admitted=False)
    def update(**fields):
        state.update(fields);temp=out/'status.json.tmp';temp.write_text(json.dumps(state,indent=2));temp.replace(out/'status.json')
    update()
    lockpath=out/'allocation.lock' if args.host_kind=='slurm' else root/'queue'/f'GPU{args.gpu}.lock'
    lock=lockpath.open('a');fcntl.flock(lock,fcntl.LOCK_EX)
    try:
        if args.host_kind=='v100':
            update(stage='GPU_health_gate')
            subprocess.run(['/usr/bin/python3','<V100_SERVER_ROOT>/dft_truthset/v100_health_gate_v1.py',
                '--mode','wait-launch','--gpu',str(args.gpu),'--stable-samples','3','--interval-sec','60',
                '--jsonl',str(out/'health.jsonl')],check=True)
        smi='/usr/lib/wsl/lib/nvidia-smi' if args.host_kind=='v100' else 'nvidia-smi'
        gpu_index=str(args.gpu)
        if args.host_kind=='slurm':
            gpu_index=os.environ.get('SLURM_JOB_GPUS','0').split(',')[0]
        observation=subprocess.check_output([smi,'--id='+gpu_index,
            '--query-gpu=index,uuid,name,memory.used,temperature.gpu,utilization.gpu','--format=csv,noheader'],text=True)
        (out/'GPU_before.csv').write_text(observation)
        fields=[x.strip() for x in observation.strip().split(',')]
        if int(fields[4])>78:raise RuntimeError('GPU above conservative launch temperature')
        env=os.environ.copy();env.update(OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2')
        if args.host_kind!='slurm':env['CUDA_VISIBLE_DEVICES']=str(args.gpu)
        visible=env.get('CUDA_VISIBLE_DEVICES')
        if not visible:raise RuntimeError('No assigned visible GPU; CPU fallback forbidden')
        update(stage='GPU_model_parity',CUDA_VISIBLE_DEVICES=visible)
        package=root/'deployment/portable_probe_v1'
        subprocess.run([sys.executable,str(package/'portable_model_probe.py'),'--root',str(package),
            '--device','cuda:0','--allow-standalone','--output',str(out/'GPU_parity.json')],env=env,check=True)
        report=json.loads((out/'GPU_parity.json').read_text())
        if report['all_comparisons_passed'] is not True:raise ValueError('GPU parity failed')
        update(stage='complete',finished_utc=datetime.now(timezone.utc).isoformat())
    except Exception as exc:update(stage='failed',error=str(exc));raise

if __name__=='__main__':main()
