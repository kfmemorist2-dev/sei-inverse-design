"""Use the verified idle P40 GPU0 without interrupting GPU1's Li3N NEB."""
from pathlib import Path
import json
import hashlib
import subprocess

ROOT=Path(__file__).resolve().parents[1]
REMOTE='<P40_ROOT>/sei_inverse_design';HOST='aiuser@<GPU_NODE_P40>'


def main():
    package=ROOT/'deployment/Li2O_2x2x2_charged_endpoints_v1'
    job='Li2O_charged_endpoints_P40_v2_20261105'
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(package),HOST+':'+REMOTE+'/deployment/'],check=True)
    alias=REMOTE+'/scripts/queue_dedicated_Li2O_endpoints_v2.py'
    worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py'
    dependency=ROOT/'scripts/normalize_VASP_text_inputs.py'
    subprocess.run(['scp','-o','BatchMode=yes',str(dependency),HOST+':'+REMOTE+'/scripts/'],check=True)
    subprocess.run(['scp','-o','BatchMode=yes',str(worker),HOST+':'+alias],check=True)
    command=(f'cd {REMOTE} || exit 2\n'
        f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'
        f'nohup runtime/p40_CPU_portable_v1_20261105/bin/python {alias} '
        f'--project {REMOTE} --job {job} --package {package.name} --host-kind p40 --gpu 0 '
        f'> queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    launch=subprocess.run(['ssh','-o','BatchMode=yes',HOST,command],check=True,timeout=20,capture_output=True,text=True)
    report=dict(job=job,host=HOST,physical_GPU=0,CPU_scientific_fallback=False,
        package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),
        worker_sha256=hashlib.sha256(worker.read_bytes()).hexdigest(),
        dependency_sha256=hashlib.sha256(dependency.read_bytes()).hexdigest(),
        previous_preflight_failure_preserved='Li2O_charged_endpoints_P40_v1_20261105: missing helper, before any DFT launch',
        observation=launch.stdout)
    (ROOT/'results/Li2O_P40_endpoint_submission.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))


if __name__=='__main__':main()
