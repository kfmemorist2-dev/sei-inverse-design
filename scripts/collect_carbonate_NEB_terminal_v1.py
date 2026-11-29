"""Collect a finished carbonate NEB archive and verify its provenance."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import tempfile
import zipfile

from archive_carbonate_NEB_terminal_v1 import JOBS, RAW_NAMES, TERMINAL

ROOT = Path(__file__).resolve().parents[1]
REMOTE = '<HPC_ROOT>/sei_inverse_design/bundles/carbonate_NEB_terminal_v1'
HOST = 'battery-server'


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def verify_archive(path, receipt, source):
    with path.open('rb') as handle:
        digest = hashlib.file_digest(handle, 'sha256').hexdigest()
    if path.stat().st_size != receipt['bytes'] or digest != receipt['sha256']:
        raise ValueError('Transferred archive differs')

    job = source['source_job']
    index = JOBS[job]
    package_prefix = f'deployment/carbonate_class{index}_NEB_GPU_v1/'
    work_prefix = f'campaigns/charged_NEB_v2/Li2CO3_class{index}_VLi_minus1/job_{job}/'
    local_package = ROOT / package_prefix
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        if len(names) != receipt['files'] or len(set(names)) != len(names):
            raise ValueError('Archive member count differs')
        if sha(archive.read('executed_archiver.py')) != source['archiver_sha256'].lower():
            raise ValueError('Executed archiver differs from submission')
        scheduler = archive.read('source_scontrol.txt').decode()
        fields = dict(re.findall(r'(?:^|\s)(\w+)=([^\s]+)', scheduler))
        if fields.get('JobId') != str(job) or fields.get('JobState') != receipt['source_state'] or fields['JobState'] not in TERMINAL:
            raise ValueError('Terminal job identity differs')
        manifest = archive.read(package_prefix+'manifest.json')
        if manifest != (local_package/'manifest.json').read_bytes():
            raise ValueError('Frozen manifest differs')
        expected = {package_prefix+'manifest.json', 'executed_archiver.py', 'source_scontrol.txt'}
        for name, digest in json.loads(manifest)['files'].items():
            member = package_prefix+name
            if sha(archive.read(member)) != digest:
                raise ValueError('Frozen source differs: '+name)
            expected.add(member)
        for name in set(names)-expected:
            member = PurePosixPath(name)
            if not name.startswith(work_prefix) or '..' in member.parts or '\\' in name or ':' in name:
                raise ValueError('Unexpected archive scope: '+name)
            relative = name[len(work_prefix):]
            if re.fullmatch(r'image0[1-5]/call_\d+\.(zip|json)', relative):
                if member.suffix == '.zip':
                    import io
                    with zipfile.ZipFile(io.BytesIO(archive.read(name))) as raw:
                        raw_names = raw.namelist()
                        if set(raw_names)-RAW_NAMES or len(set(raw_names)) != len(raw_names):
                            raise ValueError('Unexpected raw output member: '+name)
            elif not re.fullmatch(r'[A-Za-z0-9_.-]+\.(json|py|traj|log)', relative):
                raise ValueError('Unexpected campaign member: '+name)
    return fields


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('source_job', type=int, choices=JOBS)
    args = parser.parse_args()
    job = args.source_job
    source = json.loads((ROOT/f'results/carbonate_NEB_terminal_archive_submission_{job}.json').read_bytes())
    if source['source_job'] != job:
        raise ValueError('Submission source job differs')
    metadata = source['archive_job']
    accounting = subprocess.check_output(['ssh', '-o', 'BatchMode=yes', HOST,
        f'sacct -j {metadata} -X -n -P -o JobIDRaw,State,ExitCode'], text=True)
    if [str(metadata), 'COMPLETED', '0:0'] not in [row.split('|')[:3] for row in accounting.splitlines()]:
        print(f'Archive {metadata} has no successful terminal accounting record')
        return
    stem = f'job{job}_archive{metadata}'
    destination = ROOT/'results/carbonate_NEB_terminal_raw_evidence'/stem
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as temporary:
        staging = Path(temporary)
        descriptor = staging/(stem+'.json')
        subprocess.run(['scp', f'{HOST}:{REMOTE}/{descriptor.name}', str(descriptor)], check=True)
        receipt = json.loads(descriptor.read_bytes())
        archive = staging/(stem+'.zip')
        remote_archive = f'{REMOTE}/{archive.name}'
        if receipt['archive'] != remote_archive or receipt['source_job'] != job or receipt['metadata_job'] != metadata or receipt['scientific_admission'] is not False:
            raise ValueError('Remote receipt identity differs')
        subprocess.run(['scp', f'{HOST}:{remote_archive}', str(archive)], check=True)
        verify_archive(archive, receipt, source)
        receipt.update(local_file=(destination/archive.name).relative_to(ROOT).as_posix(),
                       transfer_SHA_and_length_verified=True, metadata_accounting=accounting)
        (staging/'collection_receipt.json').write_text(json.dumps(receipt, indent=2))
        staging.rename(destination)
    print(json.dumps(receipt))


if __name__ == '__main__':
    main()
