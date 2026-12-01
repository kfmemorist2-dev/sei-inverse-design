"""Slurm-only infrastructure checkpoint of terminal input-read failures."""
from pathlib import Path
import hashlib
import json
import os
import zipfile

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')


def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    selected=[]
    allowed={'INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout',
        'status.json','provenance.json','GPU_use_samples.json','input_text_encoding.json'}
    for campaign in ['GPU_migration_resume_v1','matched_adhesion_v1']:
        for folder in (ROOT/'campaigns'/campaign).glob('*/job_*'):
            path=folder/'status.json'
            if not path.exists() or json.loads(path.read_text()).get('stage')!='failed':continue
            selected.extend(p for p in folder.iterdir() if p.is_file() and p.name in allowed)
    for case in (ROOT/'campaigns/polymorph_GPU_v1').iterdir():
        if not case.is_dir():continue
        path=case/'status.json'
        if not path.exists() or json.loads(path.read_text()).get('stage')!='failed':continue
        selected.extend(p for p in case.iterdir() if p.is_file() and p.name in allowed)
        selected.extend(p for p in (case/'cut650').iterdir() if p.is_file() and p.name in allowed)
    out=ROOT/'bundles'/('GPU_input_launch_failures_'+os.environ['SLURM_JOB_ID']+'.zip')
    with zipfile.ZipFile(out,'x',zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(set(selected)):archive.write(path,path.relative_to(ROOT))
    report=dict(archive=str(out),bytes=out.stat().st_size,sha256=hashlib.sha256(out.read_bytes()).hexdigest(),
        files=len(set(selected)),licensed_PAW_or_wavefunctions_exported=False,
        scope='Terminal failed attempts only; no live scientific calculation was cancelled or overwritten')
    (ROOT/'reports/GPU_input_launch_failure_checkpoint.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))


if __name__=='__main__':main()
