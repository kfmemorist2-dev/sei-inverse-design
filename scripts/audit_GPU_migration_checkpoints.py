"""Read-back identities and digests before any cancelled calculation is resumed."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
from pymatgen.core import Structure
from ase.io import read
from ase.geometry import find_mic

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from audit_vacancy_endpoints import identify_vacancy


def main():
    base=ROOT/'results/migration_checkpoints/job_194779_r1'
    manifest=json.loads((base/'manifest.json').read_text());rows=[]
    for record in manifest['checkpoints']:
        if record.get('kind')=='NEB':
            folder=base/'Li2S_NEB';path=folder/'restart_images.traj'
            if hashlib.sha256(path.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('NEB checkpoint digest changed')
            images=read(path,index=':');moving=json.loads((ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1/metadata.json').read_text())
            same=bool(len(images)==7 and all(a.get_chemical_symbols()==images[0].get_chemical_symbols()
                and np.allclose(a.cell,images[0].cell) for a in images))
            if not same:raise ValueError('NEB image consistency failed')
            # The optimized endpoints must still match the saved minima, using
            # atom-order-respecting distances, not an unordered nearest set.
            endpoint_checks=[]
            for label,image in [('initial',images[0]),('final',images[-1])]:
                source=ROOT/'results/vacancy_endpoint_snapshots'/(label+'_CONTCAR')
                reference=read(source,format='vasp')
                if reference.get_chemical_symbols()!=image.get_chemical_symbols():raise ValueError('NEB endpoint atom order changed')
                _,lengths=find_mic(image.positions-reference.positions,reference.cell,pbc=True)
                endpoint_checks.append(dict(endpoint=label,max_displacement_from_original_minimum_A=float(max(lengths))))
            retained=all(x['max_displacement_from_original_minimum_A']<1e-6 for x in endpoint_checks)
            rows.append(dict(kind='NEB',images=len(images),consistent_order_and_cell=same,
                endpoint_checks=endpoint_checks,endpoints_retained=retained,charge_e=record['charge_e'],
                ready_geometry=retained,barrier_eV=None))
            continue
        if record.get('kind')=='static_registry':
            path=base/record['case']/'restart_POSCAR'
            original=ROOT/'campaigns/registry_force_DFT_v1'/record['case']/'POSCAR'
            equal=path.read_bytes()==original.read_bytes()
            rows.append(dict(case=record['case'],kind='static_registry',exact_input_retained=equal,ready_geometry=equal))
            continue
        case=record['case'];endpoint=record['endpoint'];folder=base/(case+'_'+endpoint)
        path=folder/'restart_POSCAR'
        if hashlib.sha256(path.read_bytes()).hexdigest()!=record['restart_POSCAR_sha256']:raise ValueError('Endpoint checkpoint digest changed')
        source=ROOT/'campaigns/transport_endpoints_v2'/case
        meta=json.loads((source/'metadata.json').read_text())
        original=Structure.from_file(source/'perfect_reference_POSCAR')
        current=Structure.from_file(path);audit=identify_vacancy(original,current)
        key='vacancy_site_in_perfect' if endpoint=='initial' else 'final_vacancy_site_in_perfect'
        identity=audit['vacancy_site_in_pristine']==meta[key]
        rows.append(dict(case=case,endpoint=endpoint,kind='charged_endpoint',audit=audit,
            expected_vacancy_site=meta[key],vacancy_identity_retained=identity,
            ready_geometry=bool(identity and audit['Li_assignment_max_A']<0.75),
            checkpoint_ionic_steps=record['converged_ionic_frames'],charge_e=record['charge_e'],NELECT=meta['NELECT'],
            endpoint_relaxation_converged=False))
    report=dict(checkpoints=rows,all_geometry_checks_passed=all(r['ready_geometry'] for r in rows),
        GPU_backend_approved=False,production_transport_admitted=False,
        note='Geometry integrity only; no converged endpoint/NEB/conductivity label is created')
    (ROOT/'results/GPU_migration_geometry_audit.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
