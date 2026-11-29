"""Prepare one explicitly charged Li-vacancy hop from a DFT-relaxed phase."""
from pathlib import Path
import json
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar,Incar,Kpoints

ROOT=Path(__file__).resolve().parents[1]

def main():
    s=Structure.from_file(ROOT/'results/server_snapshots/Li2S/CONTCAR')
    s.make_supercell([2,2,2])
    li=[i for i,x in enumerate(s) if x.specie.symbol=='Li']
    vacancy=li[0]; moving=min(li[1:],key=lambda j:s.get_distance(vacancy,j))
    distance,image=s.lattice.get_distance_and_image(s[moving].frac_coords,s[vacancy].frac_coords)
    destination=s[vacancy].frac_coords+image
    initial=s.copy(); final=s.copy()
    final.replace(moving,'Li',destination,coords_are_cartesian=False)
    initial.remove_sites([vacancy]); final.remove_sites([vacancy])
    d=ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1'; d.mkdir(parents=True,exist_ok=True)
    for name,structure in [('initial',initial),('final',final)]:
        sd=d/name; sd.mkdir(exist_ok=True)
        Poscar(structure).write_file(sd/'POSCAR')
    # Li_sv ZVAL=3, S ZVAL=6; verify against actual PAWs on the compute node.
    nelect=sum(3 if site.specie.symbol=='Li' else 6 for site in initial)+1
    incar=Incar(dict(ENCUT=750,EDIFF=1e-7,EDIFFG=-.02,PREC='Accurate',
        IBRION=2,NSW=160,ISIF=2,ISYM=0,ISPIN=1,NELECT=nelect,
        ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,ADDGRID=True,
        ALGO='Normal',NELM=160,LWAVE=False,LCHARG=False,GGA='PE'))
    incar.write_file(d/'INCAR.endpoints')
    # Pilot supercell mesh; finite-size and k convergence remain to be checked.
    Kpoints.gamma_automatic([4,4,4]).write_file(d/'KPOINTS')
    metadata=dict(phase='Li2S',defect='Li_vacancy',charge_e=-1,NELECT=nelect,
        supercell=[2,2,2],atoms=len(initial),moving_atom_after_vacancy_removal=moving-1,
        initial_hop_distance_A=float(distance),intermediate_images=5,
        method='ASE_CI_NEB_VASP_PBE_PAW54',parent='DFT_relaxed_bulk_Li2S',
        electrode_electron_reservoir='explicit_charged_defect_model_not_vacancy_formation_energy',
        limitations=['No defect concentration or conductivity inferred',
          'Charged periodic cell uses uniform compensating background',
          'Finite-size, charge-state and path completeness require subsequent validation',
          'Bulk vacancy hop is separate from the paper heterointerface path'])
    (d/'metadata.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
    print('Prepared charged Li2S vacancy hop:',len(initial),'atoms,',distance,'A')

if __name__=='__main__': main()
