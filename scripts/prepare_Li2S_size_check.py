"""Larger charged Li vacancy with the same PAW/PBE/ENCUT baseline as the pilot."""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar, Incar, Kpoints

ROOT=Path(__file__).resolve().parents[1]


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--LF-revision',action='store_true');args=parser.parse_args()
    name='Li2S_3x3x3_VLi_minus1'+('_LF_v2' if args.LF_revision else '')
    out=ROOT/'campaigns/diffusion_size_v1'/name;out.mkdir(parents=True,exist_ok=False)
    parent=ROOT/'results/server_snapshots/Li2S/CONTCAR'
    perfect=Structure.from_file(parent);perfect.make_supercell([3,3,3])
    lithium=[i for i,s in enumerate(perfect) if s.specie.symbol=='Li'];vacancy=lithium[0]
    candidates=[]
    for moving in lithium[1:]:
        distance,image=perfect.lattice.get_distance_and_image(perfect[moving].frac_coords,perfect[vacancy].frac_coords)
        candidates.append((distance,moving,image))
    distance,moving,image=min(candidates,key=lambda x:x[0])
    initial=perfect.copy();final=perfect.copy()
    final.replace(moving,'Li',perfect[vacancy].frac_coords+image)
    initial.remove_sites([vacancy]);final.remove_sites([vacancy])
    valences={'Li':3,'S':6};nelect=sum(valences[s.specie.symbol] for s in initial)+1
    base=Incar.from_file(ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1/INCAR.endpoints')
    base.update(NELECT=nelect,NSW=250,NCORE=1,NPAR=1,KPAR=1)
    records=[]
    for name,structure in [('initial',initial),('final',final)]:
        folder=out/name;folder.mkdir();Poscar(structure).write_file(folder/'POSCAR')
        base.write_file(folder/'INCAR');Kpoints.gamma_automatic([3,3,3]).write_file(folder/'KPOINTS')
        records.append(dict(endpoint=name,folder=name))
    Poscar(perfect).write_file(out/'perfect_reference_POSCAR')
    if args.LF_revision:
        for path in out.rglob('*'):
            if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    metadata=dict(case=out.name,phase='Li2S',supercell=[3,3,3],atoms=len(initial),charge_e=-1,NELECT=nelect,
        vacancy_site_in_perfect=vacancy,final_vacancy_site_in_perfect=moving,
        moving_atom_after_removal=moving-(moving>vacancy),hop_distance_A=float(distance),
        imposed_vacancy_fraction=1/len(lithium),expected_paw_valence=valences,ENCUT_eV=750,kmesh=[3,3,3],
        parent_CONTCAR_sha256=hashlib.sha256(parent.read_bytes()).hexdigest(),
        comparison_case='Li2S_2x2x2_23atom_qminus1_ENCUT750_k4',
        comparison_note='Larger cell and slightly denser reciprocal sampling; k convergence is a separate check',
        neutral_defect_or_equilibrium_carrier_population=False,ionic_conductivity_S_cm=None)
    (out/'metadata.json').write_text(json.dumps(metadata,indent=2))
    files={str(p.relative_to(out)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in out.rglob('*') if p.is_file()}
    manifest=dict(metadata=metadata,records=records,files=files,
        private_PAW_source='parity_inputs/charged_vacancy_endpoint/POTCAR',
        force_acceptance_eV_A=.025,requires_actual_GPU_backend_parity=True,production_transport_admitted=False)
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2))
    print(json.dumps(metadata,indent=2))


if __name__=='__main__':main()
