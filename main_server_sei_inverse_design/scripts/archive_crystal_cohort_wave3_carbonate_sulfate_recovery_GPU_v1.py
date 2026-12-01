"""Retain public evidence at the end of each allocated Level 1 array task."""
from pathlib import Path
import hashlib
import json
import os
import sys
import zipfile

ROOT = Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
CASE = 'crystal_cohort_wave3_carbonate_sulfate_recovery_GPU_v1'
ALLOWED = {'POSCAR','CONTCAR','INCAR','KPOINTS','OUTCAR','OSZICAR','vasprun.xml',
           'vasp.stdout','vasp.stderr','GPU_backend.json','completed.json','input_text_encoding.json'}


def main():
    job = int(os.environ['SLURM_JOB_ID'])
    index = int(os.environ['SLURM_ARRAY_TASK_ID'])
    package = ROOT/'deployment'/CASE
    manifest = package/'manifest.json'
    config = json.loads(manifest.read_bytes())
    entry = config['materials'][index]
    work = ROOT/'campaigns/crystal_cohort_wave3_carbonate_sulfate_recovery_GPU_v1'/entry['case']/f'job_{job}'
    destination = ROOT/'bundles'/CASE
    destination.mkdir(parents=True, exist_ok=True)
    target = destination/f'job{job}.zip'
    pending = target.with_suffix('.zip.partial')
    selected = [manifest,Path(__file__),package/entry['POSCAR'],package/entry['case']/'source.cif']
    selected.extend(package.glob("*.py"))
    selected.extend(package/entry['case']/n for n in ['source_audit.json','restart_seed_POSCAR'])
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
