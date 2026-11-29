"""Export canonical phase labels and interface masks; no reference energies."""
from pathlib import Path
import hashlib
import json
import numpy as np
from monty.serialization import loadfn
from ase import Atoms
from ase.io import write

ROOT=Path(__file__).resolve().parents[1]

def main():
    campaign=ROOT/'campaigns/mixture_geometry_v1/LiF_Li2S_101_101'
    manifest=json.loads((campaign/'manifest.json').read_text())
    frames=[]
    for row in manifest['structures']:
        source=campaign/row['case']/'structure.json'
        if hashlib.sha256(source.read_bytes()).hexdigest()!=row['structure_sha256']:raise ValueError('Geometry changed')
        s=loadfn(source)
        labels=np.array(s.site_properties['interface_label'])
        atoms=Atoms(symbols=[site.specie.symbol for site in s],cell=s.lattice.matrix,
            scaled_positions=s.frac_coords,pbc=True)
        normal=np.cross(*s.lattice.matrix[:2]);normal/=np.linalg.norm(normal)
        z=atoms.positions@normal
        middle=(z[labels=='substrate'].max()+z[labels=='film'].min())/2
        atoms.new_array('phase_id',(labels=='film').astype(int))
        atoms.new_array('interface_mask',np.abs(z-middle)<=4)
        atoms.info.update(case=row['case'],target_fraction=row['target_nominal_LiF_volume_fraction'],
            actual_fraction=row['achieved_nominal_LiF_volume_fraction'],source_sha256=row['structure_sha256'])
        frames.append(atoms)
    target=ROOT/'deployment/fraction_probe_v1';target.mkdir(exist_ok=True)
    write(target/'geometries.extxyz',frames,format='extxyz')
    (target/'manifest.json').write_text(json.dumps(dict(structures=len(frames),
        file_sha256=hashlib.sha256((target/'geometries.extxyz').read_bytes()).hexdigest(),
        source_manifest_sha256=hashlib.sha256((campaign/'manifest.json').read_bytes()).hexdigest(),
        reference_DFT_labels=0,scope='Prospective static model-disagreement probes only'),indent=2))
    print('Exported',len(frames),'structures with phase and internal-interface masks')

if __name__=='__main__':main()
