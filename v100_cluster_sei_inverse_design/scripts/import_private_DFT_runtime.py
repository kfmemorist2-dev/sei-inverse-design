"""Runtime installation only; scientific work must use a GPU queue afterwards."""
from pathlib import Path,PurePosixPath
import argparse
import hashlib
import json
import os
import shutil
import tarfile

def sha(path):
    digest=hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):digest.update(block)
    return digest.hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True)
    p.add_argument('--archive',type=Path,required=True);p.add_argument('--sha256',required=True);args=p.parse_args()
    if sha(args.archive)!=args.sha256:raise ValueError('Private transfer digest mismatch')
    dest=args.project/'runtime/periodic_DFT_portable_v1';dest.mkdir(mode=0o700,exist_ok=False)
    with tarfile.open(args.archive) as archive:
        for member in archive:
            name=PurePosixPath(member.name)
            if name.is_absolute() or '..' in name.parts or name.parts[0]!='runtime' or not (member.isdir() or member.isfile()):
                raise ValueError('Unsafe private runtime member')
            relative=Path(*name.parts[1:]);target=dest/relative
            if member.isdir():target.mkdir(parents=True,exist_ok=True);continue
            target.parent.mkdir(parents=True,exist_ok=True)
            with archive.extractfile(member) as source,target.open('wb') as stream:shutil.copyfileobj(source,stream,8*1024*1024)
            target.chmod(member.mode & 0o777)
    manifest=json.loads((dest/'manifest.json').read_text())
    for name,digest in manifest['libraries_and_inputs'].items():
        if sha(dest/name)!=digest:raise ValueError('Imported runtime file differs: '+name)
    report=dict(stage='installed_requires_actual_GPU_parity',runtime=str(dest),
        archive_sha256=args.sha256,binary_sha256=manifest['binary_sha256'],
        manifest_sha256=sha(dest/'manifest.json'),licensed_runtime_exported_to_local_backup=False,
        actual_GPU_parity_accepted=False)
    (args.project/'queue/private_DFT_runtime_import.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report))

if __name__=='__main__':main()
