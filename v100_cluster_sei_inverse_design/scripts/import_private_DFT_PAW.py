"""Install a private PAW supplement without replacing any approved runtime."""
from pathlib import Path,PurePosixPath
import argparse
import hashlib
import json
import shutil
import tarfile


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True)
    p.add_argument('--archive',type=Path,required=True);p.add_argument('--sha256',required=True);args=p.parse_args()
    if sha(args.archive)!=args.sha256:raise ValueError('Private PAW archive digest differs')
    dest=args.project/'runtime/private_PAW_supplement_v1';dest.mkdir(mode=0o700,exist_ok=False)
    with tarfile.open(args.archive) as archive:
        manifest=json.load(archive.extractfile('runtime/manifest.json'))
        allowed=set(manifest['files'])|{'manifest.json'}
        for member in archive:
            name=PurePosixPath(member.name)
            if name.is_absolute() or '..' in name.parts or name.parts[0]!='runtime' or not(member.isdir() or member.isfile()):
                raise ValueError('Unsafe PAW supplement member')
            relative=Path(*name.parts[1:]);target=dest/relative
            if member.isdir():target.mkdir(parents=True,exist_ok=True);continue
            if relative.as_posix() not in allowed:raise ValueError('Unexpected PAW supplement member')
            target.parent.mkdir(parents=True,exist_ok=True)
            with archive.extractfile(member) as source,target.open('xb') as stream:shutil.copyfileobj(source,stream)
            target.chmod(0o600)
    for name,digest in manifest['files'].items():
        if sha(dest/name)!=digest:raise ValueError('PAW supplement file digest differs')
    receipt=dict(stage='private_PAW_supplement_installed',destination=str(dest),archive_sha256=args.sha256,
        manifest_sha256=sha(dest/'manifest.json'),species_metadata=manifest['species'],
        approved_DFT_binary_replaced=False,licensed_payload_stored_on_local_disk=False)
    (args.project/'queue/private_PAW_supplement_import.json').write_text(json.dumps(receipt,indent=2))
    print(json.dumps(receipt))


if __name__=='__main__':main()
