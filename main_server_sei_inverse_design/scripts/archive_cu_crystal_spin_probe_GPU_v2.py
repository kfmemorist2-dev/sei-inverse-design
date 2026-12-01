"""Retain public evidence at the end of each allocated Level 1 array task."""
from pathlib import Path
import hashlib
import json
import os
import sys
import zipfile
import argparse

ROOT = Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
CASE = 'cu_crystal_spin_probe_GPU_v1'
ALLOWED = {'POSCAR','CONTCAR','INCAR','KPOINTS','OUTCAR','OSZICAR','vasprun.xml',
           'vasp.stdout','vasp.stderr','GPU_backend.json','completed.json','input_text_encoding.json'}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('worker_exit_code', type=int)
    parser.add_argument('--source-job', type=int)
    parser.add_argument('--source-index', type=int)
    parser.add_argument('--source-array', type=int)
    args = parser.parse_args()
    job = args.source_job if args.source_job is not None else int(os.environ['SLURM_JOB_ID'])
    index = args.source_index if args.source_index is not None else int(os.environ['SLURM_ARRAY_TASK_ID'])
    array = args.source_array if args.source_array is not None else int(os.environ['SLURM_ARRAY_JOB_ID'])
    package = ROOT/'deployment'/CASE
    manifest = package/'manifest.json'
    config = json.loads(manifest.read_bytes())
    entry = config['materials'][index]
    work = ROOT/'campaigns/cu_crystal_spin_probe_GPU_v1'/entry['case']/f'job_{job}'
    destination = ROOT/'bundles'/CASE
    destination.mkdir(parents=True, exist_ok=True)
    target = destination/f'job{job}.zip'
    pending = target.with_suffix('.zip.partial')
    selected = [manifest,Path(__file__),package/entry['case']/'POSCAR',package/entry['case']/'source.cif']
    selected.extend(package.glob("*.py"))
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
    receipt = dict(source_job=job,array_job=array,archiver_job=int(os.environ['SLURM_JOB_ID']),index=index,
                   material_id=entry['material_id'],worker_exit_code=args.worker_exit_code,archive=str(target),
                   bytes=target.stat().st_size,sha256=digest.hexdigest(),scientific_admission=False)
    path = target.with_suffix('.json')
    pending = path.with_suffix('.json.partial')
    pending.write_text(json.dumps(receipt,indent=2))
    pending.replace(path)


if __name__=='__main__':
    main()
