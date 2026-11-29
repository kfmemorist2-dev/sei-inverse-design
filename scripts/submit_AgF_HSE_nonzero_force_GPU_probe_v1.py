"""Queue four HSE nonzero-force static comparisons after the existing P40 GPU1 lock."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,re,subprocess,tempfile

ROOT=Path(__file__).resolve().parents[1]
REMOTE='<P40_ROOT>/sei_inverse_design';HOST='aiuser@<GPU_NODE_P40>';JOB='AgF_HSE_nonzero_force_P40_v1_20261108'
OPTIONS=['-o','BatchMode=yes','-o','ConnectTimeout=12']
def sha(data):return hashlib.sha256(data).hexdigest()
def ssh(command):return subprocess.check_output(['ssh',*OPTIONS,HOST,command],text=True)

def main():
    receipt_path=ROOT/'results/AgF_HSE_nonzero_force_GPU_submission_v1.json'
    if receipt_path.exists():raise ValueError('Existing submitted handle must be checked; do not duplicate')
    package=ROOT/'deployment/AgF_HSE_nonzero_force_GPU_probe_v1';manifest=(package/'manifest.json').read_bytes();config=json.loads(manifest)
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen numerical control differs')
    alias='queue_AgF_HSE_nonzero_force_GPU_probe_v1.py';ssh(f'test ! -e {REMOTE}/deployment/{package.name} && test ! -e {REMOTE}/queue/{JOB} && test ! -e {REMOTE}/scripts/{alias}')
    subprocess.run(['scp',*OPTIONS,'-r',str(package),HOST+':'+REMOTE+'/deployment/'],check=True)
    worker=package/alias;subprocess.run(['scp',*OPTIONS,str(worker),HOST+':'+REMOTE+'/scripts/'+alias],check=True)
    with tempfile.TemporaryDirectory() as tmp:
        for source,expected in [(f'deployment/{package.name}/manifest.json',sha(manifest)),('scripts/'+alias,sha(worker.read_bytes()))]:
            target=Path(tmp)/Path(source).name;subprocess.run(['scp',*OPTIONS,HOST+':'+REMOTE+'/'+source,str(target)],check=True)
            if sha(target.read_bytes())!=expected:raise ValueError('Remote worker/manifest readback differs')
    command=f'cd {REMOTE} || exit 2\nOPENBLAS_NUM_THREADS=1 nohup runtime/p40_CPU_portable_v1_20261105/bin/python scripts/{alias} --project {REMOTE} --job {JOB} --package {package.name} --host-kind p40 --gpu 1 > queue/{JOB}.launcher.log 2>&1 < /dev/null &\nprintf "%s\\n" "$!"\n'
    value=ssh(command).strip()
    if not re.fullmatch(r'[1-9][0-9]*',value):raise ValueError('Unexpected launcher output; inspect queue before retry')
    receipt=dict(job=JOB,controller_pid=int(value),GPU=1,package=package.relative_to(ROOT).as_posix(),package_manifest_sha256=sha(manifest),worker_sha256=sha(worker.read_bytes()),
        new_static_calls=4,CPU_scientific_fallback=False,waits_for_existing_GPU_lock=True,source_NEB_restarted=False,size_convergence_admitted=False,utc=datetime.now(timezone.utc).isoformat())
    receipt_path.write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))

if __name__=='__main__':main()
