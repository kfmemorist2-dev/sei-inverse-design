"""Prepare one neutral, low-formal-dipole coherent interface relaxation."""
from pathlib import Path
import json
import math
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar,Incar,Kpoints

ROOT=Path(__file__).resolve().parents[1]

def main():
    source=ROOT/'results/atomistic_interfaces/LiF_Li2S_101_101/candidate-0001.cif'
    s=Structure.from_file(source).get_sorted_structure()
    charges={'Li':1,'F':-1,'S':-2}
    assert abs(sum(charges[x.specie.symbol] for x in s))<1e-8
    normal=np.cross(*s.lattice.matrix[:2]); normal/=np.linalg.norm(normal)
    heights=s.cart_coords@normal
    levels=sorted({round(float(z),4) for z in heights})
    low,high=levels[1]+.001,levels[-2]-.001
    movable=[bool(low<z<high) for z in heights]
    assert 0<sum(movable)<len(s)
    d=ROOT/'campaigns/interface_pilot_v1/LiF_Li2S_101_101'; d.mkdir(parents=True,exist_ok=True)
    Poscar(s,selective_dynamics=[[x,x,x] for x in movable]).write_file(d/'POSCAR')
    mesh=[max(1,math.ceil(v/.35)) for v in s.lattice.reciprocal_lattice.abc[:2]]+[1]
    Kpoints.gamma_automatic(mesh).write_file(d/'KPOINTS')
    Incar(dict(ENCUT=1050,PREC='Accurate',EDIFF=1e-6,EDIFFG=-.04,NSW=180,
        IBRION=2,ISIF=2,ISYM=0,ISPIN=1,ISMEAR=0,SIGMA=.05,
        LREAL=False,LASPH=True,ADDGRID=True,LWAVE=False,LCHARG=False,
        LDIPOL=True,IDIPOL=3,DIPOL=[.5,.5,.5],NELM=180,ALGO='Normal',GGA='PE')).write_file(d/'INCAR')
    meta=dict(source=str(source.relative_to(ROOT)),atoms=len(s),mobile_atoms=sum(movable),
        fixed_layers_at_each_end=2,kmesh=mesh,paw_order=[{'Li':'Li_sv','F':'F','S':'S'}[x] for x in Poscar(s).site_symbols],
        status='prepared_geometry_relaxation_pilot',electronic_charge=0,
        formation_energy=None,ionic_barrier=None,
        caveats=['Input in-plane lattice comes from matched experimental seeds',
           'No interface energy until identically strained reference slabs are computed',
           'k mesh, slab thickness, vacuum, terminations and lateral displacement require convergence',
           'Fixed outer atomic layers follow the original interface relaxation concept'])
    (d/'metadata.json').write_text(json.dumps(meta,indent=2))
    print('Prepared interface:',len(s),'atoms;',sum(movable),'mobile;',mesh)

if __name__=='__main__':main()
