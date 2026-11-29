"""Map original builder labels to DFT atom identities, then separate rigid fragments."""
from pathlib import Path
import hashlib
import io
import json
import zipfile
import numpy as np
from scipy.optimize import linear_sum_assignment
from pymatgen.core import Structure
from pymatgen.analysis.interfaces.coherent_interfaces import CoherentInterfaceBuilder
from pymatgen.analysis.interfaces.zsl import ZSLGenerator
from pymatgen.io.vasp import Poscar,Incar

ROOT=Path(__file__).resolve().parents[1]

def sha(payload):return hashlib.sha256(payload).hexdigest()


def main():
    out=ROOT/'campaigns/matched_adhesion_v1';out.mkdir(exist_ok=False)
    old=ROOT/'results/atomistic_interfaces/LiF_Li2S_101_101'
    old_manifest=json.loads((old/'manifest.json').read_text())
    settings=old_manifest['settings']
    a=Structure.from_file(ROOT/settings['substrate']);b=Structure.from_file(ROOT/settings['film'])
    builder=CoherentInterfaceBuilder(substrate_structure=a,film_structure=b,
        substrate_miller=tuple(settings['substrate_hkl']),film_miller=tuple(settings['film_hkl']),label_index=True,
        zslgen=ZSLGenerator(max_area=settings['max_area'],max_length_tol=settings['length_tolerance'],max_angle_tol=settings['angle_tolerance']))
    original=next(builder.get_interfaces(tuple(old_manifest['candidates'][0]['termination']),gap=2,
        vacuum_over_film=15,film_thickness=10,substrate_thickness=10,in_layers=False))
    m=json.loads((ROOT/'results/server_bundles/manifest.json').read_text())
    item=next(x for x in m['archives'] if x.get('kind')=='coherent_interface_completed_stages')
    archive=ROOT/'results/server_bundles'/item['file']
    if sha(archive.read_bytes())!=item['sha256']:raise ValueError('Source interface archive changed')
    prefix='campaigns/interface_pilot_v1/LiF_Li2S_101_101/'
    with zipfile.ZipFile(archive) as z:
        initial_bytes=z.read(prefix+'POSCAR');final_bytes=z.read(prefix+'CONTCAR')
        initial=Structure.from_str(initial_bytes.decode(),fmt='poscar');final=Structure.from_str(final_bytes.decode(),fmt='poscar')
        original_incar=z.read(prefix+'INCAR');kpoints=z.read(prefix+'KPOINTS');result=json.loads(z.read(prefix+'result.json'))
    if initial.composition!=original.composition or not np.allclose(initial.lattice.matrix,original.lattice.matrix,atol=1e-6):
        raise ValueError('Reconstructed builder geometry is not the original DFT input')
    if [s.specie for s in initial]!=[s.specie for s in final]:raise ValueError('DFT atom order changed during relaxation')
    mapping=np.full(len(initial),-1,int);max_distance=0
    for symbol in ['Li','S','F']:
        left=[i for i,s in enumerate(initial) if s.specie.symbol==symbol]
        right=[i for i,s in enumerate(original) if s.specie.symbol==symbol]
        distances=initial.lattice.get_all_distances(initial.frac_coords[left],original.frac_coords[right])
        rows,cols=linear_sum_assignment(distances);max_distance=max(max_distance,float(distances[rows,cols].max()))
        for i,j in zip(rows,cols):mapping[left[i]]=right[j]
    if max_distance>1e-5 or (mapping<0).any():raise ValueError('Initial atom-identity reconstruction failed')
    labels=[original.site_properties['interface_label'][i] for i in mapping]
    assignment={'LiF':[i for i,v in enumerate(labels) if v=='substrate'],
                'Li2S':[i for i,v in enumerate(labels) if v=='film']}
    for phase,indices in assignment.items():
        species=[final[i].specie.symbol for i in indices]
        factor=1 if phase=='LiF' else 2;anion='F' if phase=='LiF' else 'S'
        if species.count('Li')!=factor*species.count(anion) or len(species)!=(factor+1)*species.count(anion):
            raise ValueError('Fragment is not a neutral stoichiometric '+phase)
    records=[]
    for case,indices in [('combined',list(range(len(final)))),*assignment.items()]:
        folder=out/case;folder.mkdir()
        fragment=Structure(final.lattice,[final[i].specie for i in indices],final.frac_coords[indices],
            site_properties={'combined_atom_index':indices})
        fragment=fragment.get_sorted_structure();poscar=Poscar(fragment);poscar.write_file(folder/'POSCAR')
        incar=Incar.from_str(original_incar.decode());nelect=sum({'Li':3,'S':6,'F':7}[s.specie.symbol] for s in fragment)
        incar.update(IBRION=-1,NSW=0,ISIF=2,EDIFF=1e-7,NELECT=nelect,NCORE=1,LWAVE=False,LCHARG=False)
        incar.write_file(folder/'INCAR');(folder/'KPOINTS').write_bytes(kpoints)
        records.append(dict(case=case,atoms=len(fragment),NELECT=nelect,charge_e=0,
            POSCAR_sha256=sha((folder/'POSCAR').read_bytes()),
            original_combined_atom_indices=fragment.site_properties['combined_atom_index'],
            paw_order=[{'Li':'Li_sv','S':'S','F':'F'}[x] for x in poscar.site_symbols],
            source_interface_archive=item['file'],source_archive_sha256=item['sha256'],
            original_input_sha256=sha(initial_bytes),source_CONTCAR_sha256=sha(final_bytes),
            identity_mapping_max_distance_A=max_distance,DFT_initial_to_builder=mapping.tolist(),
            area_A2=float(np.linalg.norm(np.cross(*final.lattice.matrix[:2]))),
            numerical_scope='Matched strained cell, k mesh, XC/PAW and fixed fragment coordinates',
            prospective_property='rigid_work_of_adhesion_(EA+EB-EAB)/A_not_thermodynamic_interface_energy',
            numerical_convergence_not_complete=True,property_label=None))
    if sum(r['NELECT'] for r in records[1:])!=records[0]['NELECT']:raise ValueError('Electron/atom fragments do not partition combined system')
    (out/'manifest.json').write_text(json.dumps(dict(cases=records,source_relaxation_result=result,
        source_builder_manifest_sha256=sha((old/'manifest.json').read_bytes()),
        rigid_work_of_adhesion_J_m2=None,thermodynamic_interface_energy_J_m2=None,
        fracture_toughness=None,production_MD_admitted=False),indent=2))
    print('Prepared matched combined/LiF/Li2S static references, identity max distance',max_distance,'A')


if __name__=='__main__':main()
