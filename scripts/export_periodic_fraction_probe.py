from pathlib import Path
import hashlib
import json
import numpy as np
from monty.serialization import loadfn
from ase import Atoms
from ase.io import write

ROOT=Path(__file__).resolve().parents[1]


def main():
    base=ROOT/'campaigns/periodic_multiphase_geometry_v1'
    manifest=json.loads((base/'binary_manifest.json').read_text())
    checked=json.loads((ROOT/'results/periodic_multiphase_geometry_audit.json').read_text())
    if checked['all_geometry_checks_passed'] is not True:raise ValueError('Geometry audit has not passed')
    frames=[]
    for r in manifest['structures']:
        source=base/'binary_LiF_Li2S'/r['case']/'structure.json'
        if hashlib.sha256(source.read_bytes()).hexdigest()!=r['structure_sha256']:raise ValueError('Structure changed')
        s=loadfn(source);phase=np.array(s.site_properties['phase_label'])
        normal=np.cross(*s.lattice.matrix[:2]);normal/=np.linalg.norm(normal)
        period=float(s.lattice.matrix[2]@normal);height=np.mod(s.cart_coords@normal,period)
        height[np.isclose(height,period,atol=1e-7,rtol=0)]=0
        indices=np.argsort(height);centers=[]
        for i,index in enumerate(indices):
            other=indices[(i+1)%len(indices)]
            if phase[index]!=phase[other]:
                upper=height[other]+(period if i==len(indices)-1 else 0)
                centers.append(float((height[index]+upper)/2%period))
        if len(centers)!=2:raise ValueError('Need masks for BOTH periodic interfaces')
        distance=np.min(
            [np.abs((height-c+period/2)%period-period/2) for c in centers],axis=0)
        atoms=Atoms(symbols=[site.specie.symbol for site in s],scaled_positions=s.frac_coords,cell=s.lattice.matrix,pbc=True)
        atoms.new_array('phase_id',(phase=='Li2S').astype(int));atoms.new_array('interface_mask',distance<=4)
        atoms.info.update(case=r['case'],target_fraction=r['target_nominal_volume_fractions']['LiF'],
            actual_fraction=r['audit']['phases']['LiF']['nominal_volume_fraction'],source_sha256=r['structure_sha256'],
            periodic_unlike_interfaces=2,normal_period_A=period)
        frames.append(atoms)
    out=ROOT/'deployment/periodic_fraction_probe_v1';out.mkdir(exist_ok=False)
    write(out/'geometries.extxyz',frames,format='extxyz')
    (out/'manifest.json').write_text(json.dumps(dict(structures=len(frames),
        file_sha256=hashlib.sha256((out/'geometries.extxyz').read_bytes()).hexdigest(),
        source_manifest_sha256=hashlib.sha256((base/'binary_manifest.json').read_bytes()).hexdigest(),
        masks_include_both_periodic_interfaces=True,reference_DFT_labels=0,scope='DFT query priority only; not property ranking'),indent=2))
    print('Exported',len(frames),'dense periodic structures with two-interface masks')


if __name__=='__main__':main()
