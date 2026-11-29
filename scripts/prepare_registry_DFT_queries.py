"""Freeze highest-disagreement small geometry plus two matched registry controls."""
from pathlib import Path
import hashlib
import json
import math
import numpy as np
from monty.serialization import loadfn
from pymatgen.io.vasp import Poscar,Incar,Kpoints

ROOT=Path(__file__).resolve().parents[1]

def main():
    screen_file=ROOT/'results/dedicated_hosts/fraction_static_v1_20261105/result.json'
    screen=json.loads(screen_file.read_text())
    highest=screen['DFT_query_priority'][0]
    if highest['atoms']>100:raise ValueError('Explicit small-query budget needed')
    family=highest['case'].rsplit('_registry',1)[0]
    campaign=ROOT/'campaigns/registry_force_DFT_v1';campaign.mkdir(exist_ok=True)
    if (campaign/'manifest.json').exists():raise RuntimeError('DFT query set already frozen')
    records=[]
    for registry in [1,0,2]:
        case=family+'_registry'+str(registry)
        source=ROOT/'campaigns/mixture_geometry_v1/LiF_Li2S_101_101'/case/'structure.json'
        s=loadfn(source)
        s.add_site_property('canonical_site_index',list(range(len(s))))
        s=s.get_sorted_structure();poscar=Poscar(s)
        folder=campaign/case;folder.mkdir(exist_ok=False);poscar.write_file(folder/'POSCAR')
        mesh=[max(1,math.ceil(v/.35)) for v in s.lattice.reciprocal_lattice.abc[:2]]+[1]
        nelect=sum({'Li':3,'S':6,'F':7}[site.specie.symbol] for site in s)
        incar=Incar.from_file(ROOT/'campaigns/interface_pilot_v1/LiF_Li2S_101_101/INCAR')
        incar.update(IBRION=-1,NSW=0,EDIFF=1e-7,NELECT=nelect)
        incar.write_file(folder/'INCAR');Kpoints.gamma_automatic(mesh).write_file(folder/'KPOINTS')
        mapping=[int(i) for i in s.site_properties['canonical_site_index']]
        row=dict(case=case,atoms=len(s),NELECT=nelect,charge_e=0,kmesh=mesh,
            paw_order=[{'Li':'Li_sv','S':'S','F':'F'}[el] for el in poscar.site_symbols],
            source_structure_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
            POSCAR_sha256=hashlib.sha256((folder/'POSCAR').read_bytes()).hexdigest(),
            DFT_atom_order_to_canonical=mapping,priority='largest interface force disagreement' if registry==1 else 'matched composition and thickness registry control',
            prior_screen_sha256=hashlib.sha256(screen_file.read_bytes()).hexdigest(),
            prior_model_files=screen['model_files'],DFT_label=None,production_MD_admitted=False,
            same_structural_family='LiF_Li2S_coherent_101_101_all_fractions_and_registries')
        (folder/'metadata.json').write_text(json.dumps(row,indent=2));records.append(row)
    (campaign/'manifest.json').write_text(json.dumps(records,indent=2))
    print('Frozen three 50-atom registry DFT single-point queries; no property ranking')

if __name__=='__main__':main()
