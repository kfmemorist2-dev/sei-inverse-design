"""Queue the frozen GPU-only independent multiphase elastic pilot; never restart an existing job."""
from pathlib import Path
import hashlib
import json
import subprocess

ROOT=Path(__file__).resolve().parents[1]
REMOTE='<V100_ROOT>/sei_inverse_design'
HOST='compute@<GPU_NODE_V100>'
OPTIONS=['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes']


def main():
    package=ROOT/'deployment/periodic_DFT_elastic_LiF050_reg0_v1'
    job='periodic_DFT_elastic_LiF050_reg0_V100_v1_20261105'
    for name in ['queue_periodic_DFT_elastic.py','periodic_DFT_contract.py']:
        subprocess.run(['scp',*OPTIONS,str(ROOT/'scripts'/name),HOST+':'+REMOTE+'/scripts/'+name],check=True)
    subprocess.run(['scp',*OPTIONS,'-r',str(package),HOST+':'+REMOTE+'/deployment/'],check=True)
    command=(f'cd {REMOTE} || exit 2\n'
        f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'
        f'nohup runtime/v100_portable_v1_20261105/bin/python scripts/queue_periodic_DFT_elastic.py '
        f'--project {REMOTE} --job {job} --gpu 2 --package {package.name} '
        f'> queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    launch=subprocess.run(['ssh',*OPTIONS,HOST,command],check=True,capture_output=True,text=True,timeout=20)
    receipt=dict(job=job,GPU=2,CPU_scientific_fallback=False,
        package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),
        worker_sha256=hashlib.sha256((ROOT/'scripts/queue_periodic_DFT_elastic.py').read_bytes()).hexdigest(),
        launch_or_existing_job_observation=launch.stdout)
    (ROOT/'results/periodic_DFT_elastic_v1_submission.json').write_text(json.dumps(receipt,indent=2))
    print(json.dumps(receipt))


if __name__=='__main__':main()
