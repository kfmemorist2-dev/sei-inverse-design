"""Verify closed precondition trajectory consistency; never certify active CI barriers."""
from pathlib import Path
import argparse
import hashlib
import json
import tempfile
import zipfile
import ase
import numpy as np
from ase.io import read
from ase.mep import NEB

JOBS={'Li3N_cross_orbit_NEB_P40_v1_20261105','Li3N_direct_vertical_NEB_P40_v1_20261105'}


def sha(data):return hashlib.sha256(data).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--manifest',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    rows=[]
    for rec in json.loads(args.manifest.read_text())['checkpoints']:
        if rec['job'] not in JOBS:continue
        source=args.manifest.parent/rec['local_file']
        if source.stat().st_size!=rec['bytes'] or sha(source.read_bytes())!=rec['sha256']:raise ValueError('Transferred raw snapshot differs')
        state=rec['current_observed_state']
        if state['stage'] not in ['CI_NEB','CI_NEB_complete','CI_NEB_needs_continuation'] or state.get('precondition_converged') is not True:
            raise ValueError('Actually closed converged precondition required')
        base='campaigns/dedicated_charged_NEB_v1/'+rec['job']
        with zipfile.ZipFile(source) as z,tempfile.TemporaryDirectory() as tmp:
            trajectory=z.read(base+'/precondition.traj');log=z.read(base+'/precondition.log')
            if base+'/climb.traj' in z.namelist() and state['stage']=='CI_NEB':raise ValueError('Active CI trajectory must remain on host')
            provenance=json.loads(z.read('queue/'+rec['job']+'/provenance.json'))
            final_line=[line for line in log.decode().splitlines() if line.startswith('FIRE:')][-1]
            logged=float(final_line.split()[-1]);step=int(final_line.split()[1])
            path=Path(tmp)/'precondition.traj';path.write_bytes(trajectory)
            images=read(path,index='-7:',format='traj')
            if len(images)!=7 or any(len(a)!=31 for a in images) or any(a.get_chemical_symbols()!=images[0].get_chemical_symbols() or not np.allclose(a.cell.array,images[0].cell.array,atol=1e-7,rtol=0) for a in images):
                raise ValueError('Expected the same seven fixed-cell nitride images')
            neb=NEB(images,climb=False,method='improvedtangent',parallel=False)
            value=float(np.linalg.norm(neb.get_forces(),axis=1).max())
            if not np.isfinite(value) or abs(value-logged)>1e-6 or value>.12:raise ValueError('Closed trajectory does not reproduce the precondition force gate')
            rows.append(dict(job=rec['job'],checkpoint_sha256=rec['sha256'],precondition_trajectory_sha256=sha(trajectory),
                precondition_log_sha256=sha(log),source_ASE_version=provenance['ase_version'],audit_ASE_version=ase.__version__,
                final_precondition_step=step,logged_fmax_eV_A=logged,reconstructed_fmax_eV_A=value,precondition_force_limit_eV_A=.12,
                precondition_snapshot_force_consistent=True,final_CI_force_gate_accepted=None,barrier_eV=None,
                individual_per_force_raw_DFT_signatures_reaudited=False,production_transport_admitted=False))
    if {r['job'] for r in rows}!=JOBS:raise ValueError('Both explicitly requested precondition trajectories required')
    args.output.mkdir(parents=True,exist_ok=False)
    report=dict(rows=rows,scope='Closed precondition trajectory/log consistency only; original per-force raw files retained for independent final DFT/CI-path audit. No final barrier or conductivity.')
    (args.output/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False));(args.output/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(rows))


if __name__=='__main__':main()
