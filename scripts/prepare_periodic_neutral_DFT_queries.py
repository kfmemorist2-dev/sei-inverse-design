"""Freeze independent DFT queries from actual model-relaxed periodic atoms."""
from pathlib import Path
import hashlib
import io
import json
import math
import tarfile
from collections import Counter
from ase.io import read
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar,Kpoints,Poscar

ROOT=Path(__file__).resolve().parents[1]


def main():
    out=ROOT/'campaigns/periodic_neutral_DFT_query_v1';out.mkdir(exist_ok=False)
    selected=[(0,'LiF_050pct_registry0'),(1,'LiF_050pct_registry1'),(0,'LiF_070pct_registry0')]
    rows=[]
    for shard,name in selected:
        archive_path=ROOT/f'results/dedicated_hosts/binary_periodic_Cij_shard{shard}_v1_20261105_completed.tar.gz'
        prefix=f'binary_periodic_Cij_shard{shard}_v1_20261105/'
        with tarfile.open(archive_path) as archive:
            result=json.load(archive.extractfile(prefix+'result.json'))
            model_row=next(r for r in result['results'] if r['phase']==name)
            payload=archive.extractfile(prefix+name+'/model_relaxed.extxyz').read()
        atoms=read(io.StringIO(payload.decode()),format='extxyz');counts=Counter(atoms.get_chemical_symbols())
        # A single consistent PAW ordering, matching the original interface.
        order=[s for s in ['Li','S','F'] for _ in range(counts[s])]
        positions=[p for s in ['Li','S','F'] for symbol,p in zip(atoms.get_chemical_symbols(),atoms.positions) if symbol==s]
        structure=Structure(atoms.cell.array,order,positions,coords_are_cartesian=True)
        folder=out/name;folder.mkdir();Poscar(structure).write_file(folder/'POSCAR')
        nelect=sum(counts[s]*z for s,z in [('Li',3),('S',6),('F',7)])
        mesh=[max(1,math.ceil(v/.30)) for v in structure.lattice.reciprocal_lattice.abc]
        Incar(dict(ENCUT=1050,PREC='Accurate',EDIFF=1e-7,IBRION=-1,NSW=0,ISYM=0,ISPIN=1,
            NELECT=nelect,ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,ADDGRID=True,LWAVE=False,LCHARG=False,
            NELM=180,ALGO='Normal',GGA='PE',NCORE=1,NPAR=1,KPAR=1)).write_file(folder/'INCAR')
        Kpoints.gamma_automatic(mesh).write_file(folder/'KPOINTS')
        for path in folder.iterdir():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
        row=dict(case=name,POSCAR_sha256=hashlib.sha256((folder/'POSCAR').read_bytes()).hexdigest(),
            paw_order=['Li_sv','S','F'],atoms=len(atoms),counts=dict(counts),charge_e=0,NELECT=nelect,
            ENCUT_eV=1050,kmesh=mesh,source_model_row=model_row,
            source_geometry_sha256=hashlib.sha256(payload).hexdigest(),
            source_archive_sha256=hashlib.sha256(archive_path.read_bytes()).hexdigest(),
            kind='independent_neutral_periodic_model_validation',training_admitted=False,
            limitation='Frozen geometry query, not a relaxed DFT minimum or independent elastic tensor')
        rows.append(row)
    (out/'manifest.json').write_text(json.dumps(dict(kind='periodic_neutral_validation',cases=rows,
        neutral_charge_required=True,DFT_labels_created=0,production_MD_admitted=False),indent=2))
    print('Prepared',[(r['case'],r['atoms'],r['kmesh']) for r in rows])


if __name__=='__main__':main()
