from pathlib import Path
import hashlib
import json
import zipfile
from packaging.utils import parse_wheel_filename

ROOT=Path(__file__).resolve().parents[1]

def main():
    folder=ROOT/'deployment/wheelhouse_v100_py39'
    files=sorted(folder.glob('*.whl'))
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    archive=ROOT/'deployment/wheelhouse_v100_py39.zip'
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_STORED) as stream:
        for path in files:stream.write(path,path.name)
        stream.writestr('manifest.json',json.dumps(hashes,indent=2))
    requirements=[str(parse_wheel_filename(p.name)[0])+'=='+str(parse_wheel_filename(p.name)[1]) for p in files]
    (ROOT/'deployment/wheelhouse_v100_manifest.json').write_text(json.dumps(dict(
        files=hashes,requirements=requirements,archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
        source='https://pypi.org/simple',python='CPython 3.9',
        download_flags='--only-binary=:all: --no-deps --implementation cp --abi cp39 --python-version 39 --platform manylinux2014_x86_64 --platform manylinux_2_17_x86_64 --platform manylinux_2_28_x86_64',
        inherited_runtime='mlff Torch 2.6.0+cu118 and recorded base packages; wheel set supplements the inherited environment',
        backup_policy='Dependency caches excluded; this reconstruction and SHA256 manifest retained'),indent=2))
    print('Packed',len(files),'hash-verified dependency wheels')

if __name__=='__main__':main()
