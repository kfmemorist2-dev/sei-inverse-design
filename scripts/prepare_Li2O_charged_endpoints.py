"""Traceable Li2O q=-1 vacancy pilot from the independently relaxed bulk."""
from pathlib import Path
import hashlib
import json
import math
import re
import zipfile
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar,Kpoints,Poscar
from audit_vacancy_endpoints import identify_vacancy

ROOT=Path(__file__).resolve().parents[1]


def main():
    catalog=json.loads((ROOT/'results/server_bundles/manifest.json').read_text())
    record=next(r for r in catalog['archives'] if r['phase']=='Li2O' and not r.get('kind'))
    archive=ROOT/'results/server_bundles'/record['file']
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Bulk source differs')
    with zipfile.ZipFile(archive) as z:
        prefix='campaigns/bulk_pilot_v1/Li2O/'
        parent=z.read(prefix+'relax/CONTCAR');convergence=json.loads(z.read(prefix+'convergence.json'))
        paw=json.loads(z.read(prefix+'paw_metadata.json'))
    if not convergence['accepted']:raise ValueError('Parent DFT convergence failed')
    perfect=Structure.from_str(parent.decode(),fmt='poscar');perfect.make_supercell([2,2,2])
    lithium=[i for i,s in enumerate(perfect) if s.specie.symbol=='Li'];vacancy=lithium[0]
    candidates=[]
    for moving in lithium[1:]:
        distance,image=perfect.lattice.get_distance_and_image(perfect[moving].frac_coords,perfect[vacancy].frac_coords)
        candidates.append((distance,moving,image))
    distance,moving,image=min(candidates,key=lambda x:x[0])
    initial=perfect.copy();final=perfect.copy()
    final.replace(moving,'Li',perfect[vacancy].frac_coords+image)
    initial.remove_sites([vacancy]);final.remove_sites([vacancy])
    valence={'Li':3,'O':6};nelect=sum(valence[s.specie.symbol] for s in initial)+1
    cutoff=int(re.search(r'(\d+)$',convergence['chosen']).group(1))
    mesh=[max(1,math.ceil(v/.30)) for v in perfect.lattice.reciprocal_lattice.abc]
    out=ROOT/'deployment/Li2O_2x2x2_charged_endpoints_v1';out.mkdir(exist_ok=False)
    Poscar(perfect).write_file(out/'perfect_reference_POSCAR');records=[];audits=[]
    for name,structure,expected in [('initial',initial,vacancy),('final',final,moving)]:
        folder=out/name;folder.mkdir();Poscar(structure).write_file(folder/'POSCAR')
        Incar(dict(ENCUT=cutoff,PREC='Accurate',EDIFF=1e-7,EDIFFG=-.02,IBRION=2,NSW=200,
            ISIF=2,ISYM=0,ISPIN=1,NELECT=nelect,ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,
            ADDGRID=True,LWAVE=False,LCHARG=False,NELM=200,ALGO='Normal',GGA='PE',NCORE=1,NPAR=1,KPAR=1)).write_file(folder/'INCAR')
        Kpoints.gamma_automatic(mesh).write_file(folder/'KPOINTS')
        readback=Structure.from_file(folder/'POSCAR');audit=identify_vacancy(perfect,readback)
        if audit['vacancy_site_in_pristine']!=expected:raise ValueError('Input vacancy identity differs')
        if sum(1 if s.specie.symbol=='Li' else -2 for s in readback)!=-1 or nelect!=94:raise ValueError('Charge/stoichiometry differs')
        records.append(dict(endpoint=name,folder=name,NELECT=nelect));audits.append(dict(endpoint=name,**audit))
    for path in out.rglob('*'):
        if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    metadata=dict(case=out.name,phase='Li2O',atoms=len(initial),supercell=[2,2,2],charge_e=-1,NELECT=nelect,
        expected_paw_valence=valence,vacancy_site_in_perfect=vacancy,final_vacancy_site_in_perfect=moving,
        moving_atom_after_removal=moving-(moving>vacancy),hop_distance_A=float(distance),
        imposed_vacancy_fraction=1/len(lithium),ENCUT_eV=cutoff,kmesh=mesh,
        parent_archive=record,parent_CONTCAR_sha256=hashlib.sha256(parent).hexdigest(),
        input_vacancy_audits=audits,transport_production_admitted=False,ionic_conductivity_S_cm=None,
        limitation='Single charged vacancy with compensating background; no equilibrium population, size convergence or complete path network')
    (out/'metadata.json').write_text(json.dumps(metadata,indent=2))
    config=dict(metadata=metadata,records=records,calculation_kind='endpoint_relaxation',
        PAW_source_kind='private_supplement_components',private_PAW_components=[
            dict(file='potpaw_PBE/'+r['species']+'/POTCAR',sha256=r['sha256']) for r in paw],
        force_acceptance_eV_A=.025,training_admitted=False,production_transport_admitted=False)
    config['files']={str(p.relative_to(out)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in out.rglob('*') if p.is_file()}
    (out/'manifest.json').write_text(json.dumps(config,indent=2))
    print(json.dumps(metadata))


if __name__=='__main__':main()
