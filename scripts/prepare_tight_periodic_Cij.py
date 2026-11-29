"""Stricter derivatives of saved minima, with an additional smaller strain range."""
from pathlib import Path
import hashlib
import io
import json
import shutil
import tarfile
from ase.io import read,write

ROOT=Path(__file__).resolve().parents[1]


def main():
    audit=json.loads((ROOT/'results/periodic_binary_elastic_contract_audit.json').read_text())
    chosen=['LiF_030pct_registry1','LiF_050pct_registry0','LiF_080pct_registry1']
    out=ROOT/'deployment/periodic_binary_tight_Cij_v3';out.mkdir(exist_ok=False)
    records=[];config=None
    for case in chosen:
        row=next(r for r in audit['results'] if r['case']==case)
        job=row['source_job'];archive_path=ROOT/'results/dedicated_hosts'/(job+'_completed.tar.gz')
        with tarfile.open(archive_path) as archive:
            old=json.load(archive.extractfile(job+'/result.json'));config=old['configuration']
            payload=archive.extractfile(job+'/'+case+'/model_relaxed.extxyz').read()
        atoms=read(io.StringIO(payload.decode()),format='extxyz');path=out/(case+'.extxyz');write(path,atoms)
        records.append(dict(row['source_row']['structure_source'],file=path.name,
            previous_job=job,previous_geometry_sha256=hashlib.sha256(payload).hexdigest(),
            previous_archive_sha256=hashlib.sha256(archive_path.read_bytes()).hexdigest(),
            previous_audit_reasons=row['diagnostic_reasons']))
    shutil.copy2(ROOT/'sei.py',out/'sei.py')
    config.update(phases=records,fmax_eV_A=.0001,baseline_stress_limit_GPa=.005,
        baseline_optimizer='BFGS',baseline_filter_tolerance_factor=.5,cell_steps=1600,ionic_steps=500,
        engineering_strains=[.0025,.005,.01],
        purpose='Independent derivative-precision check; old rejected results remain preserved',
        files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2));print('Prepared three saved geometries; 36 strains, force1e-4, stress0.005GPa')


if __name__=='__main__':main()
