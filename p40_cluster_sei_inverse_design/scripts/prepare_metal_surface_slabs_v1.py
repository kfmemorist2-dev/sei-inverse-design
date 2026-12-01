#!/usr/bin/env python3
"""Generate low-index fcc metal surface slabs with ASE."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from ase.io import read, write
from ase.build import surface
from ase.constraints import FixAtoms

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--bulk-poscar',required=True)
    ap.add_argument('--out',required=True)
    ap.add_argument('--potcar',required=True)
    ap.add_argument('--metal',required=True)
    ap.add_argument('--vacuum',type=float,default=15.0)
    ap.add_argument('--layers',type=int,default=3)
    args=ap.parse_args()
    out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    bulk=read(args.bulk_poscar,format='vasp')
    metal=args.metal
    inc='''ADDGRID = True
ALGO = Normal
EDIFF = 1.0e-06
ENCUT = 700.0
GGA = Pe
IBRION = 2
ISIF = 2
ISMEAR = 1
ISPIN = 1
ISYM = 0
KPAR = 1
LASPH = True
LCHARG = False
LORBIT = 11
LREAL = False
LWAVE = False
NCORE = 1
NELM = 180
NPAR = 1
NSW = 0
PREC = Accurate
SIGMA = 0.20
'''
    meta={'source_bulk_poscar':str(args.bulk_poscar),'source_sha256':hashlib.sha256(Path(args.bulk_poscar).read_bytes()).hexdigest(),'metal':metal,'bulk_cell':bulk.cell.tolist(),'slabs':{}}
    for name,hkl in [(f'{metal}_100',(1,0,0)),(f'{metal}_110',(1,1,0)),(f'{metal}_111',(1,1,1))]:
        d=out/name; d.mkdir(exist_ok=True)
        slab=surface(bulk,hkl,layers=args.layers,vacuum=args.vacuum)
        zs=np.array([a.z for a in slab])
        levels=[]
        for z in zs:
            if not levels or abs(z-levels[-1])>1e-4: levels.append(z)
        fixed=set(levels[:2])
        cons=FixAtoms(indices=[i for i,z in enumerate(zs) if any(abs(z-f)<1e-4 for f in fixed)])
        slab.set_constraint(cons)
        write(d/'POSCAR',slab,format='vasp',direct=True,vasp5=True,sort=True)
        with open(args.potcar,'rb') as src, open(d/'POTCAR','wb') as dst: dst.write(src.read())
        (d/'INCAR').write_text(inc)
        (d/'KPOINTS').write_text('Automatic kpoint scheme\n0\nGamma\n5 5 1\n0 0 0\n')
        meta['slabs'][name]={'hkl':list(hkl),'natoms':len(slab),'layers':args.layers,'vacuum_A':args.vacuum,'cell':slab.cell.tolist(),'POSCAR_sha256':hashlib.sha256((d/'POSCAR').read_bytes()).hexdigest()}
    (out/'manifest.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta,indent=2))
if __name__=='__main__': main()
