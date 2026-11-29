"""Explicit axial/basal vacancy exchange, distinct from the running basal path."""
from pathlib import Path
import hashlib
import json
import zipfile
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar,Incar,Kpoints
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from audit_vacancy_endpoints import identify_vacancy

ROOT=Path(__file__).resolve().parents[1]


def main():
    network_file=ROOT/'results/Li_hop_networks_v1/networks.json'
    network=next(r for r in json.loads(network_file.read_text())['phases'] if r['phase']=='Li3N')
    shell=next(s for s in network['shells'] if s['connectivity']['single_connected_3D_network'])
    edge=shell['new_edges'][0];record=network['source_archive']
    archive=ROOT/'results/server_bundles'/record['file']
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Parent archive differs')
    with zipfile.ZipFile(archive) as z:
        prefix='campaigns/bulk_pilot_v1/Li3N/'
        payload=z.read(prefix+'relax/CONTCAR');paw=json.loads(z.read(prefix+'paw_metadata.json'))
        convergence=json.loads(z.read(prefix+'convergence.json'))
    if not convergence['accepted'] or hashlib.sha256(payload).hexdigest()!=network['source_CONTCAR_sha256']:
        raise ValueError('Parent geometry/convergence differs')
    parent=Structure.from_str(payload.decode(),fmt='poscar')
    orbits=SpacegroupAnalyzer(parent,symprec=.001).get_symmetry_dataset().equivalent_atoms
    a,b=edge['initial_primitive_site'],edge['final_primitive_site']
    if orbits[a]==orbits[b]:raise ValueError('Expected inequivalent axial/basal Li orbits')
    parent.add_site_property('primitive_site',list(range(len(parent))))
    perfect=parent.copy();perfect.make_supercell([2,2,2])
    vacancy=next(i for i,s in enumerate(perfect) if s.properties['primitive_site']==a)
    candidates=[]
    for i,s in enumerate(perfect):
        if s.properties['primitive_site']!=b:continue
        distance,image=perfect.lattice.get_distance_and_image(s.frac_coords,perfect[vacancy].frac_coords)
        vector=perfect.lattice.get_cartesian_coords(perfect[vacancy].frac_coords+image-s.frac_coords)
        candidates.append((distance,i,image,vector))
    distance,moving,image,vector=min(candidates,key=lambda r:r[0])
    if abs(distance-edge['distance_A'])>1e-6 or abs(vector[2])<.1:
        raise ValueError('Not the intended cross-layer distance')
    initial=perfect.copy();final=perfect.copy()
    final.replace(moving,'Li',perfect[vacancy].frac_coords+image)
    initial.remove_sites([vacancy]);final.remove_sites([vacancy])
    out=ROOT/'deployment/Li3N_cross_orbit_endpoints_v1';out.mkdir(exist_ok=False)
    Poscar(perfect).write_file(out/'perfect_reference_POSCAR')
    source=ROOT/'campaigns/transport_endpoints_v2/Li3N_VLi_minus1/initial'
    incar=Incar.from_file(source/'INCAR');incar.update(NCORE=1,NPAR=1,KPAR=1,NSW=220)
    if incar['NELECT']!=110:raise ValueError('Wrong q=-1 electron count')
    records=[];audits=[]
    for name,structure,expected in [('initial',initial,vacancy),('final',final,moving)]:
        folder=out/name;folder.mkdir();Poscar(structure).write_file(folder/'POSCAR')
        incar.write_file(folder/'INCAR');(folder/'KPOINTS').write_bytes((source/'KPOINTS').read_bytes())
        readback=Structure.from_file(folder/'POSCAR');audit=identify_vacancy(perfect,readback)
        if audit['vacancy_site_in_pristine']!=expected:raise ValueError('Read-back vacancy identity differs')
        if sum(3 if s.specie.symbol=='Li' else 5 for s in readback)+1!=110:raise ValueError('Electron/stoichiometry contract differs')
        records.append(dict(endpoint=name,folder=name,NELECT=110));audits.append(dict(endpoint=name,**audit))
    for path in out.rglob('*'):
        if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    metadata=dict(case=out.name,phase='alpha_Li3N',atoms=31,supercell=[2,2,2],charge_e=-1,NELECT=110,
        expected_paw_valence={'Li':3,'N':5},vacancy_site_in_perfect=vacancy,final_vacancy_site_in_perfect=moving,
        moving_atom_after_removal=moving-(moving>vacancy),hop_distance_A=float(distance),moving_displacement_A=vector.tolist(),
        primitive_Li_sites=[a,b],primitive_Li_orbits=[int(orbits[a]),int(orbits[b])],
        same_symmetry_orbit=False,equal_endpoint_energies_required=False,
        endpoint_energy_difference_interpretation='Different vacancy-site energies are allowed; forward/reverse barriers must retain their own reference',
        source_network_sha256=hashlib.sha256(network_file.read_bytes()).hexdigest(),parent_archive=record,
        parent_CONTCAR_sha256=hashlib.sha256(payload).hexdigest(),input_vacancy_audits=audits,
        ENCUT_eV=int(incar['ENCUT']),kmesh=list(Kpoints.from_file(source/'KPOINTS').kpts[0]),
        ionic_conductivity_S_cm=None,transport_production_admitted=False,
        limitation='Inequivalent-site charged vacancy pilot; size, charge concentration, endpoint basin survival and saddle all require verification')
    (out/'metadata.json').write_text(json.dumps(metadata,indent=2))
    config=dict(metadata=metadata,records=records,calculation_kind='endpoint_relaxation',
        PAW_source_kind='private_supplement_components',private_PAW_components=[dict(file='potpaw_PBE/'+r['species']+'/POTCAR',sha256=r['sha256']) for r in paw],
        force_acceptance_eV_A=.025,production_transport_admitted=False,training_admitted=False)
    config['files']={str(p.relative_to(out)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in out.rglob('*') if p.is_file()}
    (out/'manifest.json').write_text(json.dumps(config,indent=2));print(json.dumps(metadata))


if __name__=='__main__':main()
