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
    if sha(args.archive)!=args.sha256:raise ValueError('Patch archive hash differs')
    dest=args.project/'runtime/periodic_DFT_portable_v1';base=json.loads((dest/'manifest.json').read_text())
    with tarfile.open(args.archive) as archive:
        manifest=json.load(archive.extractfile('runtime/patch_manifest.json'))
        if manifest['base_binary_sha256']!=base['binary_sha256']:raise ValueError('Wrong base runtime for patch')
        allowed=set(manifest['files'])|{'patch_manifest.json'}
        for member in archive:
            path=PurePosixPath(member.name)
            if path.is_absolute() or '..' in path.parts or path.parts[0]!='runtime' or not(member.isfile() or member.isdir()):
                raise ValueError('Unsafe patch member')
            relative=Path(*path.parts[1:]);target=dest/relative
            if member.isdir():target.mkdir(parents=True,exist_ok=True);continue
            if str(relative.as_posix()) not in allowed or target.exists():raise ValueError('Unexpected/previous patch target')
            target.parent.mkdir(exist_ok=True,parents=True)
            with archive.extractfile(member) as source,target.open('xb') as stream:shutil.copyfileobj(source,stream)
            target.chmod(member.mode & 0o777)
    for name,digest in manifest['files'].items():
        if sha(dest/name)!=digest:raise ValueError('Patched file hash mismatch')
    candidate=json.loads((dest/'binary_candidates/aux_v2.json').read_text())
    report=dict(stage='auxiliary_AVX2_patch_installed_requires_GPU_parity',patch_archive_sha256=args.sha256,
        binary_sha256=candidate['binary_sha256'],base_binary_preserved=True,
        licensed_payload_stored_on_local_disk=False,actual_GPU_parity_accepted=False)
    (args.project/'queue/private_DFT_patch_import.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))

if __name__=='__main__':main()
