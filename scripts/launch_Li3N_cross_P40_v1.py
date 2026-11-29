"""Queue cross-orbit endpoints behind the existing GPU1 basal NEB lock."""
from pathlib import Path
import hashlib
import json
import subprocess

ROOT=Path(__file__).resolve().parents[1]
REMOTE='<P40_ROOT>/sei_inverse_design';HOST='aiuser@<GPU_NODE_P40>'


def main():
    package=ROOT/'deployment/Li3N_cross_orbit_endpoints_v1'
    job='Li3N_cross_orbit_endpoints_P40_v1_20261105'
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(package),HOST+':'+REMOTE+'/deployment/'],check=True)
    alias=REMOTE+'/scripts/queue_Li3N_cross_endpoints_v1.py'
    worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py'
    subprocess.run(['scp','-o','BatchMode=yes',str(worker),HOST+':'+alias],check=True)
    command=(f'cd {REMOTE} || exit 2\n'
        f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'
        'test -f scripts/normalize_VASP_text_inputs.py || exit 3\n'
        f'nohup runtime/p40_CPU_portable_v1_20261105/bin/python {alias} '
        f'--project {REMOTE} --job {job} --package {package.name} --host-kind p40 --gpu 1 '
        f'> queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    observation=subprocess.run(['ssh','-o','BatchMode=yes',HOST,command],check=True,capture_output=True,text=True,timeout=20)
    report=dict(job=job,host=HOST,physical_GPU=1,waits_for_existing_basal_NEB_GPU_lock=True,
        CPU_scientific_fallback=False,package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),
        worker_sha256=hashlib.sha256(worker.read_bytes()).hexdigest(),observation=observation.stdout)
    (ROOT/'results/Li3N_cross_P40_submission.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))


if __name__=='__main__':main()
