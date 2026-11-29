"""Rigid cleavage pilot: neutral halves, constant box, fixed atom geometry.

This measures a specified 0 K work of separation, not fracture toughness.
"""
from pathlib import Path
import json
import math
import numpy as np
from pymatgen.core import Structure
from pymatgen.core.surface import SlabGenerator
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.io.vasp import Poscar,Incar,Kpoints

ROOT=Path(__file__).resolve().parents[1]

def main():
    dest=ROOT/'campaigns/cleavage_pilot_v1'; dest.mkdir(parents=True,exist_ok=True)
    entries=[]
    for phase,hkl,cutoff in [('LiF',(1,0,0),1050),('Li2S',(1,1,0),750)]:
        source=ROOT/f'results/server_snapshots/{phase}/CONTCAR'
        crystal=SpacegroupAnalyzer(Structure.from_file(source),symprec=.01).get_conventional_standard_structure()
        crystal.add_oxidation_state_by_element({'Li':1,'F':-1,'S':-2})
        candidates=SlabGenerator(crystal,hkl,20,25,center_slab=True,
            primitive=True,reorient_lattice=True).get_slabs(symmetrize=False)
        valid=[]
        for slab in candidates:
            s=slab.get_orthogonal_c_slab()
            q=np.array([x.specie.oxi_state for x in s])
            if abs(q.sum())>1e-8: continue
            z=s.cart_coords[:,2]
            levels=sorted({round(float(v),5) for v in z})
            mid=(z.min()+z.max())/2
            cuts=[(a+b)/2 for a,b in zip(levels[:-1],levels[1:])
                  if abs(q[z<(a+b)/2].sum())<1e-8 and np.sum(z<(a+b)/2)>=len(s)*.3
                  and np.sum(z>(a+b)/2)>=len(s)*.3]
            if cuts: valid.append((s,min(cuts,key=lambda x:abs(x-mid))))
        if not valid: raise ValueError('No neutral cleavage halves for '+phase)
        s,cut=min(valid,key=lambda x:len(x[0]))
        z=s.cart_coords[:,2]; upper=z>cut
        area=float(np.linalg.norm(np.cross(*s.lattice.matrix[:2])))
        reference=Structure(s.lattice,[x.specie.symbol for x in s],s.frac_coords).get_sorted_structure()
        # Sorting changes site order; regenerate the split from sorted coordinates.
        upper=reference.cart_coords[:,2]>cut
        for separation in [0.,4.,6.]:
            cart=reference.cart_coords.copy()
            cart[:,2]+=np.where(upper,separation/2,-separation/2)
            opened=Structure(reference.lattice,reference.species,cart,coords_are_cartesian=True)
            name=f'{phase}_sep{int(separation):02d}'
            d=dest/name; d.mkdir(exist_ok=True)
            Poscar(opened).write_file(d/'POSCAR')
            mesh=[max(1,math.ceil(v/.30)) for v in reference.lattice.reciprocal_lattice.abc[:2]]+[1]
            Kpoints.gamma_automatic(mesh).write_file(d/'KPOINTS')
            Incar(dict(ENCUT=cutoff,PREC='Accurate',EDIFF=1e-7,IBRION=-1,NSW=0,
                ISIF=2,ISYM=0,ISPIN=1,ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,
                ADDGRID=True,LWAVE=False,LCHARG=False,ALGO='Normal',NELM=180,GGA='PE',
                LDIPOL=True,IDIPOL=3,DIPOL=[.5,.5,.5])).write_file(d/'INCAR')
            meta=dict(case=name,phase=phase,hkl=hkl,separation_A=separation,
                area_A2=area,atoms=len(reference),kmesh=mesh,
                lower_atoms=int((~upper).sum()),upper_atoms=int(upper.sum()),
                cleavage_halves_formal_charge_e=[0,0],
                minimum_external_vacuum_A=float(reference.lattice.c-(z.max()-z.min())-separation),
                geometry='rigid_cleavage_in_constant_cell',fracture_toughness=None,
                note='Unrelaxed work of separation only; slab/k/vacuum and separation plateau require validation')
            (d/'metadata.json').write_text(json.dumps(meta,indent=2))
            entries.append(meta)
    (dest/'manifest.json').write_text(json.dumps(entries,indent=2))
    print([(x['case'],x['atoms'],x['kmesh']) for x in entries])

if __name__=='__main__':main()
