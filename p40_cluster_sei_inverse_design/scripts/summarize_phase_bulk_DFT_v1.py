#!/usr/bin/env python3
"""Summarize phase bulk DFT relaxations and update the matrix."""
import argparse, hashlib, json
from pathlib import Path
from ase.io import read

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--dep',required=True)
    ap.add_argument('--queue',required=True)
    ap.add_argument('--matrix',required=True)
    ap.add_argument('--phases',nargs='+',required=True)
    args=ap.parse_args()
    dep=Path(args.dep); queue=Path(args.queue)
    rows=[]
    for phase in args.phases:
        d=dep/phase
        atoms=read(d/'OUTCAR')
        energy=float(atoms.get_potential_energy())
        forces=atoms.get_forces()
        stress=atoms.get_stress(voigt=False)
        row={
            'phase':phase,
            'natoms':len(atoms),
            'energy_eV':energy,
            'max_force_eV_A':float(abs(forces).max()),
            'stress_GPa':(stress*160.21766208).tolist(),
            'cell_A':atoms.cell.tolist(),
            'INCAR_sha256':hashlib.sha256((d/'INCAR').read_bytes()).hexdigest(),
            'POSCAR_sha256':hashlib.sha256((d/'POSCAR').read_bytes()).hexdigest(),
            'CONTCAR_sha256':hashlib.sha256((d/'CONTCAR').read_bytes()).hexdigest(),
            'OUTCAR_sha256':hashlib.sha256((d/'OUTCAR').read_bytes()).hexdigest(),
            'raw_dir':str(d),
        }
        rows.append(row)
    result={'job':'phase_bulk_DFT_P40_v1_20261106','results':rows}
    (queue/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    mp=Path(args.matrix)
    mat=json.loads(mp.read_text())
    mat['phase_bulk_DFT']={'status':'completed_independent_PBE_bulk_relaxation','results':rows}
    mp.write_text(json.dumps(mat,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__': main()


