"""Deploy immutable held-out labels and queue a real CUDA comparison on V100 GPU2."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
HOST = 'compute@<GPU_NODE_V100>'
REMOTE = '<V100_ROOT>/sei_inverse_design'
OPTIONS = ['-i', str(Path.home()/'.ssh/id_ed25519_v100_cluster'), '-o', 'IdentitiesOnly=yes', '-o', 'BatchMode=yes']


def main():
    source = ROOT/'datasets/periodic_independent_validation_v2'
    package = ROOT/'deployment/periodic_independent_validation_v2'
    if package.exists():
        for name in ['manifest.json', 'frames.extxyz']:
            if (source/name).read_bytes() != (package/name).read_bytes():
                raise ValueError('Immutable deployment differs')
    else:
        shutil.copytree(source, package)
    manifest = json.loads((package/'manifest.json').read_text())
    if manifest['frames'] != 3 or manifest['training_admitted']:
        raise ValueError('Expected three held-out static labels')
    subprocess.run(['scp', *OPTIONS, '-r', str(package), HOST+':'+REMOTE+'/deployment/'], check=True)
    script = ROOT/'scripts/queue_GPU_validation_and_training.py'
    alias = REMOTE+'/scripts/queue_periodic_force_validation_v2.py'
    subprocess.run(['scp', *OPTIONS, str(script), HOST+':'+alias], check=True)
    job = 'periodic_independent_force_validation_V100_v2_20261105'
    command = (f'cd {REMOTE} || exit 2\n'
        f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'
        f'nohup runtime/v100_portable_v1_20261105/bin/python {alias} '
        f'--project {REMOTE} --job {job} --gpu 2 --host-kind v100 --task force-validation '
        '--data-package periodic_independent_validation_v2 --additional-model-package fourphase_candidate_v2 '
        f'> queue/{job}.launcher.log 2>&1 < /dev/null &')
    observation = subprocess.run(['ssh', *OPTIONS, HOST, command], check=True, timeout=20, capture_output=True, text=True)
    receipt = dict(job=job, host=HOST, GPU=2, dataset_frames=3, training_admitted=False,
        independent_chemical_families=1, package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),
        executed_script_sha256=hashlib.sha256(script.read_bytes()).hexdigest(), launch_or_existing_job_observation=observation.stdout)
    (ROOT/'results/periodic_validation_v2_submission.json').write_text(json.dumps(receipt, indent=2))
    print(json.dumps(receipt))


if __name__ == '__main__':
    main()
