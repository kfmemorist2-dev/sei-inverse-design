#!/usr/bin/env python3
"""Prepare PBE bulk-relaxation inputs for the SEI phases with locally available PAW data."""
import argparse, hashlib, json, shutil
from pathlib import Path
import numpy as np
from ase.io import read, write

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--project',required=True)
    ap.add_argument('--out',required=True)
    ap.add_argument('--paw-root',required=True)
    ap.add_argument('--phases',nargs='+',required=True)
    args=ap.parse_args()
    out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    paw=Path(args.paw_root)
    meta={'source_project':args.project,'phases':{}}
    for phase in args.phases:
        src=Path(args.project)/'queue'/'zeroP_foundation_8phases_v2_20261105'/phase/'model_relaxed.extxyz'
        atoms=read(src)
        d=out/phase; d.mkdir(exist_ok=True)
        write(d/'POSCAR',atoms,format='vasp',direct=True,vasp5=True,sort=True)
        lines=(d/'POSCAR').read_text().splitlines()
        syms=lines[5].split(); counts=[int(x) for x in lines[6].split()]
        pot=''
        for sym,n in zip(syms,counts):
            folder='Li_sv' if sym=='Li' else sym
            pot += (paw/folder/'POTCAR').read_text()
        (d/'POTCAR').write_text(pot)
        (d/'INCAR').write_text('''ADDGRID = True
ALGO = Normal
EDIFF = 1.0e-06
ENCUT = 700.0
GGA = Pe
IBRION = 2
ISIF = 3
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
NSW = 100
PREC = Accurate
SIGMA = 0.05
''')
        (d/'KPOINTS').write_text('Automatic kpoint scheme\n0\nGamma\n3 3 3\n0 0 0\n')
        meta['phases'][phase]={'source':str(src),'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'natoms':len(atoms),'formula':atoms.get_chemical_formula(),'POSCAR_sha256':hashlib.sha256((d/'POSCAR').read_bytes()).hexdigest(),'POTCAR_sha256':hashlib.sha256((d/'POTCAR').read_bytes()).hexdigest()}
    (out/'manifest.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta,indent=2))
if __name__=='__main__': main()
