"""Continue unfinished minimizations from saved atoms; keep failed tensors intact."""
from pathlib import Path
import hashlib
import io
import json
import shutil
import tarfile
from ase.io import read,write

ROOT=Path(__file__).resolve().parents[1]


def main():
    raw=ROOT/'results/dedicated_hosts/binary_periodic_Cij_shard1_v1_20261105_completed.tar.gz'
    prefix='binary_periodic_Cij_shard1_v1_20261105/'
    out=ROOT/'deployment/periodic_binary_shard1_continue_v2';out.mkdir(exist_ok=False)
    with tarfile.open(raw) as archive:
        result=json.load(archive.extractfile(prefix+'result.json'));config=result['configuration'];rows=[]
        for row in result['results']:
            # A completed baseline with negative Cij is preserved for separate
            # stability diagnostics; restarting its minimum does not fix it.
            if row['baseline_optimizer_converged'] and row['baseline_pressure_converged']:continue
            case=row['phase'];name=prefix+case+'/model_relaxed.extxyz'
            payload=archive.extractfile(name).read();atoms=read(io.StringIO(payload.decode()),format='extxyz')
            frame=out/(case+'.extxyz');write(frame,atoms)
            record=dict(row['structure_source'],file=frame.name,continuation_from=name,
                continuation_geometry_sha256=hashlib.sha256(payload).hexdigest(),
                initial_force_eV_A=row['baseline_max_force_eV_A'],
                source_archive_sha256=hashlib.sha256(raw.read_bytes()).hexdigest())
            rows.append(record)
    shutil.copy2(ROOT/'sei.py',out/'sei.py')
    config.update(phases=rows,cell_steps=1600,baseline_optimizer='BFGS',
        continuation_policy='Continue failed baselines from last geometry; no force/stress thresholds loosened',
        files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2))
    print('Continuation inputs:',len(rows),'actual saved structures; thresholds unchanged')


if __name__=='__main__':main()
