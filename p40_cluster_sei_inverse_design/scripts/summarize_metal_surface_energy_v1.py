#!/usr/bin/env python3
"""Compute pilot metal surface energies from existing bulk and slab VASP results."""
from pathlib import Path
from datetime import datetime, timezone
import argparse, json, math
import numpy as np
from ase.io import read

def area_A2(cell):
    # use the first two lattice vectors for slab cross-sectional area
    a=np.asarray(cell)[0]
    b=np.asarray(cell)[1]
    return float(np.linalg.norm(np.cross(a,b)))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--project',required=True)
    ap.add_argument('--job',required=True)
    args=ap.parse_args()
    root=Path(args.project)
    out=root/'queue'/args.job
    out.mkdir(parents=True, exist_ok=True)
    bulk_job=root/'queue'/'reference_metal_DFT_P40_v1_20261106'/'result.json'
    bulk=json.loads(bulk_job.read_text())
    bulk_by_phase={r['phase']:r for r in bulk['results']}
    slabs={
      'Li': root/'queue'/'Li_surface_reference_DFT_P40_v1_20261106'/'result.json',
      'Ag': root/'queue'/'Ag_surface_reference_DFT_P40_v1_20261110'/'result.json'
    }
    rows=[]
    for phase, slab_path in slabs.items():
        slab=json.loads(slab_path.read_text())
        if not slab.get('results'): raise ValueError('No slab results')
        bulk_row=bulk_by_phase[phase]
        bulk_e_per_atom=float(bulk_row['energy_per_atom_eV'])
        for row in slab['results']:
            folder=Path(row['raw_dir'])
            atoms=read(folder/'POSCAR', format='vasp')
            area=area_A2(atoms.cell)
            n=len(atoms)
            dE=float(row['energy_eV']) - n*bulk_e_per_atom
            gamma_J_m2=dE*1.602176634e-19/(2*area*1e-20)
            rows.append({
              'phase':phase,
              'case':row['case'],
              'atoms':n,
              'bulk_energy_per_atom_eV':bulk_e_per_atom,
              'slab_energy_eV':row['energy_eV'],
              'slab_area_A2':area,
              'excess_energy_eV':dE,
              'surface_energy_J_m2':gamma_J_m2,
              'slab_POSCAR_sha256':row['POSCAR_sha256'],
              'slab_OUTCAR_sha256':row['OUTCAR_sha256'],
              'slab_vasprun_xml_sha256':row['vasprun_xml_sha256'],
              'raw_dir':str(folder),
              'status':'complete_requires_k_vacuum_thickness_convergence_audit',
              'production_accepted':False
            })
    result={'job':args.job,'created_utc':datetime.now(timezone.utc).isoformat(),
            'scope':'Pilot surface energies from existing PBE bulk/slab results only; no k/vacuum/thickness convergence claim',
            'results':rows,'production_accepted':False}
    (out/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__': main()
