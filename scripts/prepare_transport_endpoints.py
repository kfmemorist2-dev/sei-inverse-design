"""Two more explicit charged-vacancy pilots; no concentration/conductivity claim."""
from pathlib import Path
import hashlib
import io
import json
import math
import numpy as np
import zipfile
from collections import Counter
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.io.vasp import Poscar,Incar,Kpoints

ROOT=Path(__file__).resolve().parents[1]

def main():
    target=ROOT/'campaigns/transport_endpoints_v2';target.mkdir(exist_ok=True)
    if (target/'manifest.json').exists():raise RuntimeError('Inputs already frozen')
    raw=ROOT/'results/server_bundles';archives=json.loads((raw/'manifest.json').read_text())['archives']
    jobs=[]
    for phase,scale in [('LiF',[3,3,3]),('Li3N',[2,2,2])]:
        record=next(r for r in archives if r['phase']==phase and not r.get('kind'))
        source=raw/record['file']
        if hashlib.sha256(source.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Raw archive hash mismatch')
        with zipfile.ZipFile(source) as archive:
            data=archive.read(f'campaigns/bulk_pilot_v1/{phase}/relax/CONTCAR')
        primitive=Structure.from_str(data.decode(),fmt='poscar')
        equivalents=SpacegroupAnalyzer(primitive,symprec=.01).get_symmetry_dataset().equivalent_atoms
        primitive.add_site_property('parent_equivalent_site',[int(i) for i in equivalents])
        perfect=primitive.copy();perfect.make_supercell(scale)
        lithium=[i for i,s in enumerate(perfect) if s.specie.symbol=='Li']
        # Largest Li Wyckoff orbit selects the basal Li family of alpha-Li3N.
        groups=Counter(perfect.site_properties['parent_equivalent_site'][i] for i in lithium)
        group=max(groups,key=groups.get)
        equivalent_li=[i for i in lithium if perfect.site_properties['parent_equivalent_site'][i]==group]
        vacancy=equivalent_li[0]
        candidates=[]
        for i in equivalent_li[1:]:
            distance,image=perfect.lattice.get_distance_and_image(perfect[i].frac_coords,perfect[vacancy].frac_coords)
            vector=perfect.lattice.get_cartesian_coords(perfect[vacancy].frac_coords+image-perfect[i].frac_coords)
            if phase=='Li3N' and abs(vector[2])>.05:continue
            candidates.append((distance,i,image,vector))
        distance,moving,image,vector=min(candidates,key=lambda row:row[0])
        initial=perfect.copy();final=perfect.copy()
        final.replace(moving,'Li',perfect[vacancy].frac_coords+image,coords_are_cartesian=False)
        initial.remove_sites([vacancy]);final.remove_sites([vacancy])
        valence={'Li':3,'F':7,'N':5};nelect=sum(valence[s.specie.symbol] for s in initial)+1
        conv=json.loads((ROOT/f'results/server_snapshots/{phase}/convergence.json').read_text())
        if not conv['accepted']:raise ValueError('Parent not numerically converged')
        import re
        cutoff=int(re.search(r'(\d+)$',conv['chosen']).group(1))
        case=target/(phase+'_VLi_minus1');case.mkdir(exist_ok=False)
        Poscar(perfect).write_file(case/'perfect_reference_POSCAR')
        mesh=[max(1,math.ceil(length/.30)) for length in perfect.lattice.reciprocal_lattice.abc]
        meta=dict(phase=phase,charge_e=-1,NELECT=nelect,supercell=scale,atoms=len(initial),
            pristine_Li_sites=len(lithium),imposed_vacancy_fraction=1/len(lithium),
            vacancy_site_in_perfect=vacancy,moving_site_in_perfect=moving,
            final_vacancy_site_in_perfect=moving,moving_atom_after_removal=moving-(moving>vacancy),
            moving_displacement_A=vector.tolist(),hop_distance_A=float(distance),
            selected_parent_Li_orbit=int(group),path='same_Li_Wyckoff_orbit_basal_hop' if phase=='Li3N' else 'nearest_Li_same_orbit',
            parent_CONTCAR_sha256=hashlib.sha256(data).hexdigest(),parent_archive=record['file'],
            ENCUT_eV=cutoff,kmesh=mesh,expected_paw_valence=valence,
            limitations=['Single imposed charged vacancy and uniform compensating background',
                'No equilibrium defect/carrier population or conductivity inferred',
                'Supercell, k mesh, charge state and other paths require independent checks',
                'Fixed pristine bulk lattice; endpoint minima and vacancy identities must be audited before NEB'],
            transport_production_admitted=False,ionic_conductivity_S_cm=None)
        for name,structure in [('initial',initial),('final',final)]:
            folder=case/name;folder.mkdir()
            Poscar(structure).write_file(folder/'POSCAR')
            Incar(dict(ENCUT=cutoff,PREC='Accurate',EDIFF=1e-7,EDIFFG=-.02,
                IBRION=2,NSW=180,ISIF=2,ISYM=0,ISPIN=1,NELECT=nelect,
                ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,ADDGRID=True,
                LWAVE=False,LCHARG=False,NELM=180,ALGO='Normal',GGA='PE')).write_file(folder/'INCAR')
            Kpoints.gamma_automatic(mesh).write_file(folder/'KPOINTS')
            jobs.append(dict(case=case.name,endpoint=name,phase=phase))
        (case/'metadata.json').write_text(json.dumps(meta,indent=2))
        print(phase,len(initial),'atoms; q=-1; NELECT',nelect,'hop',distance,'A; k',mesh)
    (target/'manifest.json').write_text(json.dumps(jobs,indent=2))

if __name__=='__main__':main()
