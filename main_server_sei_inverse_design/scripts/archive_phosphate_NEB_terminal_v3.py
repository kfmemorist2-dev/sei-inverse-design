"""Archive a terminal phosphate migration job on a Slurm compute node."""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import zipfile

ROOT = Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
TERMINAL = {'COMPLETED', 'FAILED', 'CANCELLED', 'TIMEOUT', 'NODE_FAIL', 'OUT_OF_MEMORY', 'PREEMPTED'}
RAW_NAMES = {'INCAR', 'KPOINTS', 'POSCAR', 'CONTCAR', 'OUTCAR', 'OSZICAR', 'vasprun.xml', 'vasp.stdout'}


def main():
    metadata_job = int(os.environ['SLURM_JOB_ID'])
    job = int(sys.argv[1])
    scheduler = subprocess.check_output(['scontrol', 'show', 'job', str(job), '-o'], universal_newlines=True)
    fields = dict(re.findall(r'(?:^|\s)(\w+)=([^\s]+)', scheduler))
    if fields.get('JobId') != str(job) or fields.get('JobState') not in TERMINAL:
        raise ValueError('Matching terminal source required')

    package = ROOT / 'deployment/phosphate_class0_NEB_GPU_v1'
    execution = ROOT / 'deployment/phosphate_class0_NEB_GPU_cold_start_v3'
    source = ROOT / 'campaigns/charged_NEB_phosphate_cold_start_v3/Li3PO4_class0_VLi_minus1' / ('job_%d' % job)
    manifest = json.loads((package / 'manifest.json').read_bytes())
    selected = [package / 'manifest.json']
    for name, expected in manifest['files'].items():
        path = package / name
        if package.resolve() not in path.resolve().parents or path.name in {'POTCAR', 'WAVECAR', 'CHGCAR', 'CHG', 'WAVEDER'}:
            raise ValueError('Unexpected frozen package member')
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError('Frozen package file differs: ' + name)
        selected.append(path)

    execution_manifest = execution / 'manifest.json'
    selected.append(execution_manifest)
    for name, digest in json.loads(execution_manifest.read_bytes())['files'].items():
        path = execution / name
        if path.parent != execution or path.suffix != '.py' or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError('Execution package differs')
        selected.append(path)
    log = ROOT / 'logs' / ('phosphate_class0_NEB_%d.log' % job)
    if log.is_file():
        selected.append(log)

    if source.is_dir():
        selected.extend(path for path in source.iterdir() if path.is_file() and path.suffix in {'.json', '.py', '.traj', '.log'})
        for path in sorted(source.glob('image*/call_*')):
            if path.suffix == '.json':
                selected.append(path)
            elif path.suffix == '.zip' and zipfile.is_zipfile(str(path)):
                with zipfile.ZipFile(str(path)) as raw:
                    if set(raw.namelist()) - RAW_NAMES or len(raw.namelist()) != len(set(raw.namelist())):
                        raise ValueError('Unexpected raw call member: ' + str(path))
                selected.append(path)

    destination = ROOT / 'bundles/phosphate_NEB_terminal_v3'
    destination.mkdir(parents=True, exist_ok=True)
    target = destination / ('job%d_archive%d.zip' % (job, metadata_job))
    partial = target.with_suffix('.zip.partial')
    with zipfile.ZipFile(str(partial), 'x', zipfile.ZIP_STORED) as archive:
        archive.writestr('source_scontrol.txt', scheduler)
        archive.writestr('executed_archiver.py', Path(__file__).read_bytes())
        for path in sorted(selected):
            archive.write(str(path), path.relative_to(ROOT).as_posix())
    partial.replace(target)
    digest = hashlib.sha256()
    with target.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    receipt = dict(source_job=job, metadata_job=metadata_job, source_state=fields['JobState'],
                   archive=str(target), bytes=target.stat().st_size, sha256=digest.hexdigest(),
                   files=len(selected) + 2, scientific_admission=False)
    descriptor = target.with_suffix('.json')
    temporary = descriptor.with_suffix('.json.partial')
    temporary.write_text(json.dumps(receipt, indent=2))
    temporary.replace(descriptor)
    print(json.dumps(receipt))


if __name__ == '__main__':
    main()
