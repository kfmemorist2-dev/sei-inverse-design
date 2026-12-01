"""User-authorized dedicated-host worker; isolated environment and fixed probes."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import fcntl
import json
import os
import subprocess
import sys
import time
import hashlib
import zipfile


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--project',type=Path,required=True)
    parser.add_argument('--job',required=True)
    parser.add_argument('--gpu',type=int)
    parser.add_argument('--offline-archive',type=Path)
    parser.add_argument('--recover-from',type=Path)
    args=parser.parse_args()
    root=args.project.resolve();out=root/'queue'/args.job
    out.mkdir(parents=True,exist_ok=False)
    state=dict(job=args.job,pid=os.getpid(),hostname=os.uname().nodename,
        created_utc=datetime.now(timezone.utc).isoformat(),
        user_authorization='Dedicated hosts may use background queues; main cluster remains Slurm',
        stage='waiting_for_queue_lock',production_MD_admitted=False)
    def update(**fields):
        state.update(fields)
        tmp=out/'status.json.tmp';tmp.write_text(json.dumps(state,indent=2));tmp.replace(out/'status.json')
    def call(command,**kwargs):
        print('RUN',command,flush=True)
        subprocess.run([str(x) for x in command],check=True,**kwargs)
    update()
    lock=(root/'queue/worker.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX)
    update(stage='initializing')
    if args.recover_from:
        predecessor=json.loads(args.recover_from.read_text())
        if predecessor['stage']=='complete':
            update(stage='skipped_predecessor_succeeded',predecessor_status=str(args.recover_from));return
        if predecessor['stage']!='failed':
            update(stage='blocked_predecessor_not_terminal',predecessor_status=str(args.recover_from));return
    env=os.environ.copy();env.update(OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',PYTHONUNBUFFERED='1',CUDA_VISIBLE_DEVICES='')
    try:
        # Read only the existing environment; pip writes into the new venv.
        info=json.loads(subprocess.check_output([sys.executable,'-c',
            'import json,site,importlib.metadata as m;print(json.dumps(dict(site=site.getsitepackages(),torch=m.version("torch"))))'],text=True))
        runtime=root/'runtime'/args.job
        runtime.parent.mkdir(exist_ok=True)
        call([sys.executable,'-m','venv',runtime],env=env)
        py=runtime/'bin/python'
        site_path=subprocess.check_output([str(py),'-c','import site;print(site.getsitepackages()[0])'],text=True).strip()
        (Path(site_path)/'inherited_runtime.pth').write_text('\n'.join(info['site'])+'\n')
        constraints=out/'constraints.txt'
        constraints.write_text('torch=='+info['torch']+'\n')
        update(stage='installing_isolated_dependencies',runtime=str(runtime),base_torch=info['torch'])
        if args.offline_archive:
            wheelhouse=out/'wheelhouse';wheelhouse.mkdir()
            with zipfile.ZipFile(args.offline_archive) as archive:
                digests=json.loads(archive.read('manifest.json'))
                for name,digest in digests.items():
                    if Path(name).name!=name or not name.endswith('.whl'):raise ValueError('Unsafe wheel archive')
                    payload=archive.read(name)
                    if hashlib.sha256(payload).hexdigest()!=digest:raise ValueError('Offline wheel hash mismatch')
                    (wheelhouse/name).write_bytes(payload)
            index=['--no-index','--find-links',wheelhouse]
        else:index=['--index-url','https://pypi.org/simple','--retries','1','--timeout','15']
        call([py,'-m','pip','install',*index,'--only-binary=:all:',
            '--constraint',constraints,'numpy==2.0.2','ase==3.26.0','e3nn==0.6.0','sevenn==0.13.0'],env=env)
        with (out/'pip_freeze.txt').open('w') as stream:call([py,'-m','pip','freeze'],stdout=stream,env=env)
        package=root/'deployment/portable_probe_v1'
        common=[py,package/'portable_model_probe.py','--root',package,'--allow-standalone']
        update(stage='CPU_parity')
        call(common+['--device','cpu','--output',out/'CPU_parity.json'],env=env)
        cpu=json.loads((out/'CPU_parity.json').read_text())
        if cpu['all_comparisons_passed'] is not True:raise ValueError('CPU portability gate failed')
        if args.gpu is not None:
            smi='/usr/lib/wsl/lib/nvidia-smi'
            health=Path('<V100_SERVER_ROOT>/dft_truthset/v100_health_gate_v1.py')
            while True:
                update(stage='GPU_health_gate',physical_gpu=args.gpu)
                call(['/usr/bin/python3',health,'--mode','wait-launch','--gpu',args.gpu,
                    '--stable-samples','3','--interval-sec','60','--jsonl',out/'health.jsonl'],env=env)
                memory=int(subprocess.check_output([smi,'--id='+str(args.gpu),
                    '--query-gpu=memory.used','--format=csv,noheader,nounits'],text=True).strip())
                if memory<256:break
                update(stage='waiting_for_free_GPU',observed_memory_used_MiB=memory)
                time.sleep(60)
            gpuenv=env.copy();gpuenv['CUDA_VISIBLE_DEVICES']=str(args.gpu)
            update(stage='GPU_parity',physical_gpu=args.gpu)
            call(common+['--device','cuda:0','--output',out/'GPU_parity.json'],env=gpuenv)
            gpu=json.loads((out/'GPU_parity.json').read_text())
            if gpu['all_comparisons_passed'] is not True:raise ValueError('GPU portability gate failed')
        update(stage='complete',finished_utc=datetime.now(timezone.utc).isoformat(),
            interpretation='Portability only. No new DFT accuracy, training or MD admission.')
    except Exception as exc:
        update(stage='failed',error=str(exc),finished_utc=datetime.now(timezone.utc).isoformat());raise


if __name__=='__main__':main()
