#!/usr/bin/env python3
"""Prepare a small frozen-ion DFT elastic pilot for LiF from its relaxed bulk cell."""
import argparse, hashlib, json, shutil
from pathlib import Path
import numpy as np
from ase.io import read, write

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--source',required=True)
    ap.add_argument('--potcar',required=True)
    ap.add_argument('--out',required=True)
    ap.add_argument('--strains',nargs='+',type=float,default=[0.005,0.01])
    args=ap.parse_args()
    out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    ref=read(args.source,format='vasp')
    meta={'source':str(args.source),'source_sha256':hashlib.sha256(Path(args.source).read_bytes()).hexdigest(),'cases':{}}
    for magnitude in args.strains:
      for component in range(6):
        for sign in [-1,1]:
          name=f'strain_{magnitude:.3f}_{component}_{sign:+d}'
          d=out/name; d.mkdir(exist_ok=True)
          atoms=ref.copy()
          eps=np.zeros((3,3))
          if component<3:
            eps[component,component]=sign*magnitude
          else:
            a,b=[(1,2),(0,2),(0,1)][component-3]
            eps[a,b]=eps[b,a]=sign*magnitude/2
          values,vectors=np.linalg.eigh(np.eye(3)+2*eps)
          deformation=(vectors*np.sqrt(values))@vectors.T
          atoms.set_cell(ref.cell@deformation.T,scale_atoms=True)
          write(d/'POSCAR',atoms,format='vasp',direct=True,vasp5=True,sort=True)
          shutil.copyfile(args.potcar,d/'POTCAR')
          (d/'INCAR').write_text('''ADDGRID = True
ALGO = Normal
EDIFF = 1.0e-06
ENCUT = 700.0
GGA = Pe
IBRION = -1
ISIF = 2
ISMEAR = 0
ISPIN = 1
ISYM = 2
KPAR = 1
LASPH = True
LCHARG = False
LORBIT = 11
LREAL = False
LWAVE = False
NCORE = 1
NELM = 200
NPAR = 1
NSW = 0
PREC = Accurate
SIGMA = 0.05
''')
          (d/'KPOINTS').write_text('Automatic kpoint scheme\n0\nGamma\n5 5 5\n0 0 0\n')
          meta['cases'][name]={'magnitude':magnitude,'component':component,'sign':sign,'deformation_gradient':deformation.tolist(),'POSCAR_sha256':hashlib.sha256((d/'POSCAR').read_bytes()).hexdigest()}
    (out/'manifest.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta,indent=2))
if __name__=='__main__': main()
