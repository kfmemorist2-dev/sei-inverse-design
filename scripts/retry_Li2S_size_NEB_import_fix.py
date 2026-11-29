"""Repair a confirmed pre-science import failure; retain the failed launch unchanged."""
from pathlib import Path
import hashlib
import json
import subprocess

ROOT=Path(__file__).resolve().parents[1]


def main():
    remote='<V100_ROOT>/sei_inverse_design';host='compute@<GPU_NODE_V100>'
    options=['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes']
    old='Li2S_size_NEB_V100_v1_20261105';job='Li2S_size_NEB_V100_v2_20261105'
    state=json.loads(subprocess.check_output(['ssh',*options,host,'cat '+remote+'/queue/'+old+'/status.json'],text=True))
    if state['stage']!='failed' or state['error']!="No module named 'queue_dedicated_DFT_parity_UUID_v3'":raise ValueError('Not the confirmed pre-science failure')
    package=ROOT/'deployment/Li2S_size_NEB_V100_v1';manifest=json.loads((package/'manifest.json').read_text())
    for name,digest in manifest['files'].items():
        if hashlib.sha256((package/name).read_bytes()).hexdigest()!=digest:raise ValueError('Actual admitted package changed')
    meta=manifest['metadata']
    if meta['NELECT']!=322 or meta['atoms']!=80 or 'ENCUT_eV' not in meta or 'kmesh' not in meta:
        raise ValueError('Incomplete 80atom NEB physical contract')
    alias=remote+'/scripts/queue_Li2S_size_NEB_v2.py'
    subprocess.run(['scp',*options,str(ROOT/'scripts/queue_dedicated_pair_NEB_v3.py'),host+':'+alias],check=True)
    command=(f'cd {remote} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
        f'OPENBLAS_NUM_THREADS=1 nohup runtime/v100_portable_v1_20261105/bin/python {alias} --project {remote} --job {job} --package {package.name} '
        f'--host-kind v100 --gpu 2 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    result=subprocess.run(['ssh',*options,host,command],check=True,capture_output=True,text=True,timeout=20)
    (ROOT/'results/Li2S_size_NEB_import_repair_submission.json').write_text(json.dumps(dict(job=job,GPU=2,failed_launch=state,
        failed_launch_preserved=True,science_from_failed_launch_restarted=False,
        package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),observation=result.stdout),indent=2))
    print('Queued canonical-parser import repair as '+job+'; fresh three-sample GPU health gate retained')


if __name__=='__main__':main()
