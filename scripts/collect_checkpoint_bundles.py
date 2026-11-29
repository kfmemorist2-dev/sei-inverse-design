"""Download only enumerated small archives and retain immutable manifests."""
from pathlib import Path
import hashlib
import json
import re
import subprocess

ROOT=Path(__file__).resolve().parents[1]
REMOTE='battery-server:<HPC_ROOT>/sei_inverse_design/bundles/'

def main():
    d=ROOT/'results/server_bundles';d.mkdir(parents=True,exist_ok=True)
    old=d/'manifest.json'
    if old.exists():
        payload=old.read_bytes();old_json=json.loads(payload)
        (d/('manifest_'+old_json['created_utc']+'.json')).write_bytes(payload)
    incoming=d/'manifest_latest.json'
    subprocess.run(['scp',REMOTE+'manifest.json',str(incoming)],check=True)
    payload=incoming.read_bytes();j=json.loads(payload)
    for row in j['archives']:
        name=row['file']
        if not re.fullmatch(r'[A-Za-z0-9_.-]+\.zip',name):raise ValueError('Unsafe archive name')
        target=d/name
        if not target.exists():subprocess.run(['scp',REMOTE+name,str(target)],check=True)
        if target.stat().st_size!=row['bytes'] or hashlib.sha256(target.read_bytes()).hexdigest()!=row['sha256']:
            raise ValueError('Archive verification failed: '+name)
    (d/('manifest_'+j['created_utc']+'.json')).write_bytes(payload)
    old.write_bytes(payload)
    print('Verified',len(j['archives']),'checkpoint archives from',j['created_utc'])

if __name__=='__main__':main()
