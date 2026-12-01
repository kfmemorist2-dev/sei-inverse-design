"""Retain public evidence at the end of an allocated endpoint task."""
from pathlib import Path
import hashlib
import json
import os
import sys
import zipfile

ROOT = Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
CASE = 'Li2O_3x3x3_strict_endpoints_GPU_v1'
ALLOWED = {'POSCAR','CONTCAR','INCAR','KPOINTS','OUTCAR','OSZICAR','vasprun.xml',
           'vasp.stdout','vasp.stderr','GPU_backend.json','completed.json','input_text_encoding.json'}


def main():
    job = int(os.environ['SLURM_JOB_ID'])
    index = int(os.environ['SLURM_ARRAY_TASK_ID'])
    # The legacy Slurm wrapper invokes this from scripts/. New packages freeze
    # the same archiver alongside their inputs.
    own_folder = Path(__file__).resolve().parent
    package = own_folder if own_folder.parent == ROOT/'deployment' else ROOT/'deployment'/CASE
    manifest = package/'manifest.json'
    config = json.loads(manifest.read_bytes())
    entry = config['materials'][index]
    work = ROOT/'campaigns'/config['case']/entry['case']/f'job_{job}'
    destination = ROOT/'bundles'/config['case']
    destination.mkdir(parents=True, exist_ok=True)
    target = destination/f'job{job}.zip'
    pending = target.with_suffix('.zip.partial')
    selected = [manifest, Path(__file__)]
    selected.extend(package/name for name in config['files'])
    if work.is_dir():
        selected.extend(p for p in work.iterdir() if p.is_file() and p.suffix in {'.py','.json'})
        selected.extend(p for p in work.glob('*/*') if p.is_file() and p.name in ALLOWED)
    with zipfile.ZipFile(pending,'x',zipfile.ZIP_DEFLATED) as bundle:
        for path in sorted(set(selected)):
            bundle.write(path,path.relative_to(ROOT))
    pending.replace(target)
    digest = hashlib.sha256()
    with target.open('rb') as handle:
        for block in iter(lambda:handle.read(1024*1024),b''):
            digest.update(block)
    receipt = dict(source_job=job,array_job=int(os.environ['SLURM_ARRAY_JOB_ID']),index=index,
                   material_id=entry['material_id'],worker_exit_code=int(sys.argv[1]),archive=str(target),
                   bytes=target.stat().st_size,sha256=digest.hexdigest(),scientific_admission=False)
    path = target.with_suffix('.json')
    pending = path.with_suffix('.json.partial')
    pending.write_text(json.dumps(receipt,indent=2))
    pending.replace(path)


if __name__=='__main__':
    main()
