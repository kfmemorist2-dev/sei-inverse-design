"""Keep failed original campaign intact and freeze an LF-only input revision."""
from pathlib import Path
import hashlib
import json
import shutil

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'campaigns/polymorph_GPU_v1';dest=ROOT/'campaigns/polymorph_GPU_LF_v2'
    if dest.exists():raise ValueError('New immutable campaign already exists')
    shutil.copytree(source,dest)
    files={}
    for path in dest.rglob('*'):
        if not path.is_file():continue
        before=path.read_bytes();after=before.replace(b'\r\n',b'\n');path.write_bytes(after)
        files[str(path.relative_to(dest)).replace('\\','/')]=dict(source_sha256=hashlib.sha256(before).hexdigest(),
            executed_sha256=hashlib.sha256(after).hexdigest())
    (dest/'LF_revision_provenance.json').write_text(json.dumps(dict(source_campaign='polymorph_GPU_v1',
        change='CRLF_to_LF_only',original_failed_server_stages_preserved=True,files=files),indent=2))
    print('New polymorph LF campaign frozen; original v1 untouched')


if __name__=='__main__':main()
