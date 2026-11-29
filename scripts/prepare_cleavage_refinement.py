from pathlib import Path
import hashlib
import json
import numpy as np
import zipfile
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar

ROOT=Path(__file__).resolve().parents[1]

def main():
    raw=ROOT/'results/server_bundles'
    manifest=json.loads((raw/'manifest.json').read_text())
    record=next(r for r in manifest['archives'] if r['phase']=='Li2S_sep00')
    archive=raw/record['file']
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Source archive changed')
    prefix='campaigns/cleavage_pilot_v1/Li2S_sep00/'
    with zipfile.ZipFile(archive) as stream:
        structure=Structure.from_str(stream.read(prefix+'POSCAR').decode(),fmt='poscar')
        base=json.loads(stream.read(prefix+'result.json'))['metadata']
        incar=stream.read(prefix+'INCAR');kpoints=stream.read(prefix+'KPOINTS')
    z=structure.cart_coords[:,2];ordered=np.sort(z);n=base['lower_atoms']
    if ordered[n]-ordered[n-1]<1e-5:raise ValueError('Cut crosses an atomic plane')
    cut=(ordered[n]+ordered[n-1])/2;upper=z>cut
    charges=np.array([1 if s.specie.symbol=='Li' else -2 for s in structure])
    if charges[upper].sum()!=0 or charges[~upper].sum()!=0:raise ValueError('Nonneutral cleavage half')
    target=ROOT/'campaigns/cleavage_refinement_v1';target.mkdir(exist_ok=True)
    if (target/'manifest.json').exists():raise RuntimeError('Refinement inputs already exist')
    rows=[]
    for separation in [8,10]:
        cart=structure.cart_coords.copy();cart[:,2]+=np.where(upper,separation/2,-separation/2)
        opened=Structure(structure.lattice,structure.species,cart,coords_are_cartesian=True)
        name=f'Li2S_sep{separation:02d}';case=target/name;case.mkdir(exist_ok=False)
        Poscar(opened).write_file(case/'POSCAR');(case/'INCAR').write_bytes(incar);(case/'KPOINTS').write_bytes(kpoints)
        vacuum=float(structure.lattice.c-np.ptp(cart[:,2]))
        if vacuum<15:raise ValueError('Insufficient external vacuum')
        row=dict(base,case=name,separation_A=separation,minimum_external_vacuum_A=vacuum,
            parent_archive=record['file'],parent_archive_sha256=record['sha256'],
            purpose='Check residual cleavage interaction observed between 4 and 6 Angstrom',
            original_reference_case='Li2S_sep00',property_admitted=False)
        (case/'metadata.json').write_text(json.dumps(row,indent=2));rows.append(row)
    (target/'manifest.json').write_text(json.dumps(rows,indent=2));print('Prepared 8/10 A constant-cell Li2S cleavage checks')

if __name__=='__main__':main()
