"""Single frozen HSE reference with missing profiler resolved; queue without interruption."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'deployment/AgF_HSE_static_GPU_probe_v1'
    dest=ROOT/'deployment/AgF_HSE_GPU_profile_v1';dest.mkdir(exist_ok=False)
    config=json.loads((source/'manifest.json').read_text())
    config['records']=[r for r in config['records'] if r['endpoint']=='AgF_k4_c950']
    for record in config['records']:shutil.copytree(source/record['folder'],dest/record['folder'])
    receipt=json.loads((ROOT/'results/GPU_backend_diagnostics/ACC_profiling_support_P40_v1/receipt.json').read_text())
    if not receipt['dependency_resolution_passed'] or not receipt['transfer_hash_verified']:raise ValueError('Profiler installation unverified')
    config['metadata']['case']=dest.name
    config['ACC_profiling_support']=dict(relative_file='runtime/ACC_profiling_support_v1/libaccprof.so',sha256=receipt['sha256'])
    config['source_probe_manifest_sha256']=hashlib.sha256((source/'manifest.json').read_bytes()).hexdigest()
    config['files']={str(p.relative_to(dest)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in dest.rglob('*') if p.is_file()}
    (dest/'manifest.json').write_text(json.dumps(config,indent=2))
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='AgF_HSE_profile_P40_v1_20261105'
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(dest),host+':'+remote+'/deployment/'],check=True)
    alias=remote+'/scripts/queue_AgF_HSE_profile_v1.py'
    subprocess.run(['scp','-o','BatchMode=yes',str(ROOT/'scripts/queue_dedicated_charged_endpoints.py'),host+':'+alias],check=True)
    command=(f'cd {remote} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
        f'nohup runtime/p40_CPU_portable_v1_20261105/bin/python {alias} --project {remote} --job {job} --package {dest.name} '
        f'--host-kind p40 --gpu 0 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    result=subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,capture_output=True,text=True,timeout=20)
    (ROOT/'results/AgF_HSE_profile_submission.json').write_text(json.dumps(dict(job=job,GPU=0,
        package_manifest_sha256=hashlib.sha256((dest/'manifest.json').read_bytes()).hexdigest(),
        profiler_installation=receipt,Fock_execution_admitted=False,observation=result.stdout),indent=2))
    print('Queued one frozen HSE profiling probe behind existing GPU0 science; no active task changed')


if __name__=='__main__':main()
