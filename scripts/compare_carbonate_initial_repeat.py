"""Compare two actually audited, identically specified carbonate initial relaxations."""
from pathlib import Path
import hashlib
import io
import json
import zipfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic

ROOT = Path(__file__).resolve().parents[1]


def main():
    source = ROOT/'results/remaining_transport_endpoint_audits/20261106T062625Z/analysis.json'
    rows = json.loads(source.read_text())['closed_endpoints']
    a,b = [next(v for v in rows if v['case'] == case and v['endpoint'] == 'initial')
           for case in ['Li2CO3_class0','Li2CO3_class1']]
    if not (a['endpoint_accepted'] and b['endpoint_accepted']) or a['input_sha256'] != b['input_sha256'] or a['PAW_metadata'] != b['PAW_metadata']:
        raise ValueError('Actually admitted identical inputs and PAW required')
    if a['vacancy']['vacancy_site_in_pristine'] != b['vacancy']['vacancy_site_in_pristine']:
        raise ValueError('Same actual vacancy required')
    atoms = []
    for row in [a,b]:
        archive = ROOT/'results/server_bundles'/row['raw_archive']['file']
        if hashlib.sha256(archive.read_bytes()).hexdigest() != row['raw_archive']['sha256']:
            raise ValueError('Raw archive changed')
        with zipfile.ZipFile(archive) as z:
            data = z.read(row['source_directory']+'/CONTCAR')
            if hashlib.sha256(data).hexdigest() != row['CONTCAR_sha256']:
                raise ValueError('Raw geometry changed')
            atoms.append(read(io.StringIO(data.decode()),format='vasp'))
    if atoms[0].get_chemical_symbols() != atoms[1].get_chemical_symbols() or not np.allclose(atoms[0].cell.array,atoms[1].cell.array,atol=1e-7,rtol=0):
        raise ValueError('Same ordered composition and cell required')
    _,d = find_mic(atoms[1].positions-atoms[0].positions,atoms[0].cell,pbc=True)
    report = dict(same_executed_input_and_PAW=True,energy_repeat_minus_canonical_eV=b['energy_eV']-a['energy_eV'],
        maximum_final_atom_MIC_difference_A=float(max(d)),max_force_norm_difference_eV_A=b['max_force_eV_A']-a['max_force_eV_A'],
        accepted_vacancy=a['vacancy']['vacancy_site_in_pristine'],raw_source_audit=str(source.relative_to(ROOT)),raw_source_audit_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        queued_NEB_input_modified=False,independent_new_chemical_label=False,strict_endpoint_force_005_passed=bool(a['strict_endpoint_force_005_passed'] and b['strict_endpoint_force_005_passed']),
        limitation='Repeated identical original-parent charged relaxation; agreement at pilot endpoint precision is not a tighter residual-force or full-path convergence check.')
    (ROOT/'results/carbonate_initial_repeat_agreement_v1.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(report))


if __name__ == '__main__':
    main()
