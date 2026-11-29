"""Queue five post-escape charged direction probes on dedicated V100 GPU2."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,re,subprocess,tempfile

ROOT=Path(__file__).resolve().parents[1]
REMOTE='<V100_ROOT>/sei_inverse_design';HOST='compute@<GPU_NODE_V100>';JOB='Li3N_escaped_direction_probe_V100_v1_20261108'
OPTIONS=['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes','-o','ConnectTimeout=12']
def sha(data):return hashlib.sha256(data).hexdigest()
def ssh(command):return subprocess.check_output(['ssh',*OPTIONS,HOST,command],text=True)

def main():
    receipt_path=ROOT/'results/Li3N_escaped_direction_probe_submission_v1.json'
    if receipt_path.exists():raise ValueError('Existing submitted handle must be checked; do not duplicate')
    package=ROOT/'deployment/Li3N_escaped_direction_probe_v1';manifest=(package/'manifest.json').read_bytes();config=json.loads(manifest)
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen numerical control differs')
    alias='queue_Li3N_escaped_direction_probe_v1.py';ssh(f'test ! -e {REMOTE}/deployment/{package.name} && test ! -e {REMOTE}/queue/{JOB} && test ! -e {REMOTE}/scripts/{alias}')
    subprocess.run(['scp',*OPTIONS,'-r',str(package),HOST+':'+REMOTE+'/deployment/'],check=True)
    worker=package/alias;subprocess.run(['scp',*OPTIONS,str(worker),HOST+':'+REMOTE+'/scripts/'+alias],check=True)
    with tempfile.TemporaryDirectory() as tmp:
        for source,expected in [(f'deployment/{package.name}/manifest.json',sha(manifest)),('scripts/'+alias,sha(worker.read_bytes()))]:
            target=Path(tmp)/Path(source).name;subprocess.run(['scp',*OPTIONS,HOST+':'+REMOTE+'/'+source,str(target)],check=True)
            if sha(target.read_bytes())!=expected:raise ValueError('Remote worker/manifest readback differs')
    command=f'cd {REMOTE} || exit 2\nOPENBLAS_NUM_THREADS=1 nohup runtime/v100_portable_v1_20261105/bin/python scripts/{alias} --project {REMOTE} --job {JOB} --package {package.name} --host-kind v100 --gpu 2 > queue/{JOB}.launcher.log 2>&1 < /dev/null &\nprintf "%s\\n" "$!"\n'
    value=ssh(command).strip()
    if not re.fullmatch(r'[1-9][0-9]*',value):raise ValueError('Unexpected launcher output; inspect queue before retry')
    receipt=dict(job=JOB,controller_pid=int(value),GPU=2,package=package.relative_to(ROOT).as_posix(),package_manifest_sha256=sha(manifest),worker_sha256=sha(worker.read_bytes()),
        new_static_calls=5,CPU_scientific_fallback=False,retains_three_sample_V100_health_gate=True,source_NEB_restarted=False,size_convergence_admitted=False,utc=datetime.now(timezone.utc).isoformat())
    receipt_path.write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))

if __name__=='__main__':main()
