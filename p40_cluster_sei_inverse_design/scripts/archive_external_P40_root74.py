"""Read-only scientific checkpoint for the user-confirmed separate root Slurm 74 pilot."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import hashlib
import json
import zipfile

CASE='Li3PO4_DFT_elastic_pilot_P40_v1_20261106'
ALLOWED=['INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml',
         'vasp.stdout','vasp.stderr','DOSCAR','EIGENVAL','PROCAR','IBZKPT','XDATCAR','REPORT','PCDAT']


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--project',type=Path,required=True);args=parser.parse_args()
    root=args.project.resolve();queue=root/'queue'/CASE;dep=root/'deployment'/CASE
    state=json.loads((queue/'status.json').read_text())
    if state['stage']!='complete':raise ValueError('Closed separate pilot required')
    config=json.loads((dep/'manifest.json').read_text())
    rows=[json.loads(line) for line in (queue/'cases.jsonl').read_text().splitlines() if line.strip()]
    if len(rows)!=24 or len({row['case'] for row in rows})!=24 or set(config['cases'])!={row['case'] for row in rows} or any(row['stage']!='complete' for row in rows):
        raise ValueError('All 24 unique closed cases required')
    parent=Path(config['source']).resolve().parent
    if root not in parent.parents:raise ValueError('Parent escapes project')
    selected=[dep/'manifest.json',root/'scripts/prepare_phase_DFT_elastic_pilot_v1.py',
              root/'queue'/(CASE+'.sbatch'),queue/'status.json',queue/'cases.jsonl',queue/'preparation.log',queue/'slurm-74.out']
    for case in sorted(config['cases']):
        leaf=(dep/case).resolve()
        if leaf.parent!=dep.resolve():raise ValueError('Case escapes frozen package')
        selected.extend(leaf/name for name in ALLOWED if (leaf/name).is_file())
    selected.extend(parent/name for name in ALLOWED if (parent/name).is_file())
    if any(p.is_symlink() for p in selected):raise ValueError('Do not follow scientific symlinks')
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    archive=root/'queue'/f'external_root74_closed_{stamp}.zip'
    with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
        for path in sorted(set(selected)):z.write(path,path.relative_to(root))
    report=dict(archive=str(archive),bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected)),
        separate_user_confirmed_root_job=74,source_workflow_modified=False,scientific_inputs_admitted=False,licensed_PAW_or_binaries_included=False,
        scope='All 24 closed pilot points, available neutral-parent raw outputs and preparation/protocol sources; recomputable charge/wavefunction files remain on host.')
    archive.with_suffix('.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))


if __name__=='__main__':main()
