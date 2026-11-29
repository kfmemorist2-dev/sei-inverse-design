"""Independent readback of unique polymorph defect inputs and all requested hop directions."""
from collections import Counter
from pathlib import Path
import hashlib
import json
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar
from audit_vacancy_endpoints import identify_vacancy
from polymorph_endpoint_geometry import shortest_translation
ROOT=Path(__file__).resolve().parents[1]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    package=ROOT/'deployment/polymorph_vacancy_endpoints_v1';config=json.loads((package/'manifest.json').read_text())
    rows=[];canonical={r['index']:r for r in config['unique_endpoint_requests']}
    valence={'Li':3,'N':5,'P':5,'O':6}
    if len(canonical)!=len(config['unique_endpoint_requests']):raise ValueError('Duplicate canonical indices')
    seen=set()
    for case in config['cases']:
        root=package/case['case'];phase=next(p for p in config['phases'] if p['phase']==case['phase'])
        for name,digest in case['files'].items():
            if sha(root/name)!=digest:raise ValueError('Frozen candidate differs')
        reference=Structure.from_file(root/'perfect_reference_POSCAR');structures={};endpoints=[]
        if len(reference)-1!=case['atoms']:raise ValueError('Explicit vacancy composition differs')
        for row in case['endpoints']:
            endpoint=row['endpoint'];leaf=root/endpoint;s=Structure.from_file(leaf/'POSCAR');structures[endpoint]=s
            composition=Counter(site.specie.symbol for site in reference);composition['Li']-=1
            if Counter(site.specie.symbol for site in s)!=composition:raise ValueError('Not the selected one-Li-vacancy model')
            identity=identify_vacancy(reference,s)
            if identity['vacancy_site_in_pristine']!=row['expected_vacancy_site'] or identity['Li_assignment_max_A']>1e-5:raise ValueError('Readback vacancy ambiguous')
            incar=Incar.from_file(leaf/'INCAR');actual_electrons=sum(valence[x.specie.symbol] for x in s)+1
            if incar['NELECT']!=actual_electrons or incar['NELECT']!=case['NELECT'] or case['charge_e']!=-1:raise ValueError('Defect electron charge differs')
            if incar['ENCUT']!=phase['ENCUT_eV'] or incar['ISIF']!=2 or incar['ISYM']!=0 or incar['EDIFF']!=1e-8 or incar['EDIFFG']!=-.003:raise ValueError('Endpoint relaxation contract differs')
            lines=(leaf/'KPOINTS').read_text().splitlines()
            if lines[1].strip()!='0' or not lines[2].lower().startswith('g') or [int(x) for x in lines[3].split()]!=phase['defect_kmesh']:raise ValueError('Reciprocal mesh differs')
            source=canonical[row['canonical_unique_endpoint_index']];seen.add(source['index'])
            src=package/source['case']/source['endpoint']
            if source['phase']!=case['phase'] or source['NELECT']!=case['NELECT']:raise ValueError('Unsafe canonical quantum reference')
            for name in ['POSCAR','INCAR','KPOINTS']:
                if (src/name).read_bytes()!=(leaf/name).read_bytes():raise ValueError('Canonical input alias is not byte-identical')
            if sha(package/source['case']/'perfect_reference_POSCAR')!=case['files']['perfect_reference_POSCAR']:raise ValueError('Canonical parent differs')
            endpoints.append(dict(endpoint=endpoint,charge_e=-1,NELECT=int(actual_electrons),vacancy=identity['vacancy_site_in_pristine'],canonical=source['index']))
        a,b=structures['initial'],structures['final'];difference=b.cart_coords-a.cart_coords
        expected=np.zeros_like(difference);expected[case['moving_Li_index_after_vacancy']]=-np.asarray(case['representative']['displacement_A'])
        if a.species!=b.species or not np.allclose(difference,expected,atol=1e-7,rtol=0):raise ValueError('Actual moving atom and image winding differ')
        shortest=shortest_translation(reference.lattice.matrix)['length_A'];distance=case['representative']['distance_A']
        if shortest<=2*distance+.001:raise ValueError('Supercell does not resolve intended hop')
        rows.append(dict(case=case['case'],atoms=len(a),NELECT=case['NELECT'],endpoints=endpoints,
            hop_distance_A=distance,shortest_periodic_translation_A=shortest,geometric_readback_accepted=True,
            defective_endpoint_symmetry_verified=False,DFT_result_exists=False))
    if seen!=set(canonical):raise ValueError('Unused or missing canonical endpoint request')
    out=ROOT/'results/polymorph_vacancy_inputs_audit_v1';out.mkdir(exist_ok=False)
    report=dict(manifest_sha256=sha(package/'manifest.json'),all_geometric_inputs_accepted=True,
        requested_hop_classes=len(rows),total_endpoint_references=sum(len(r['endpoints']) for r in rows),unique_DFT_endpoint_requests=len(canonical),
        cases=rows,DFT_submitted=False,ionic_conductivity_S_cm=None,training_admitted=False,
        limitation='Read-back geometry/input validation only. Ideal full-occupancy beta is not experimental partial-occupancy beta. The 31/127-atom cells resolve selected periodic hops; defect-size convergence, charged cut/k convergence, relaxed-vacancy symmetry and full phonon stability remain unverified.')
    (out/'analysis.json').write_text(json.dumps(report,indent=2));(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(out.relative_to(ROOT)),classes=len(rows),unique_endpoints=len(canonical),geometric_inputs_accepted=True)))

if __name__=='__main__':main()
