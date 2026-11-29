"""Unwrap a sampled atom path only when every image step is uniquely short."""
import numpy as np
from ase.geometry import find_mic
from pymatgen.core import Lattice

def continuous_atom_path(images,index):
    if len(images)<2:raise ValueError('At least two actual images required')
    first=images[0];cell=first.cell.array;inverse=np.linalg.inv(cell)
    lattice=Lattice(cell);radius=float(np.linalg.norm(cell,axis=1).min())+1e-6
    points=lattice.get_points_in_sphere([[0.,0.,0.]],[0.,0.,0.],radius,zip_results=False)
    shortest=float(min(distance for distance in points[1] if distance>1e-6))
    steps=[];net=np.zeros(3);image_sum=np.zeros(3,dtype=int)
    for a,b in zip(images,images[1:]):
        if a.get_chemical_symbols()!=first.get_chemical_symbols() or b.get_chemical_symbols()!=first.get_chemical_symbols() or not np.allclose(a.cell.array,cell,atol=1e-8,rtol=0) or not np.allclose(b.cell.array,cell,atol=1e-8,rtol=0):raise ValueError('Path atom order or fixed cell changed')
        raw=b.positions[index]-a.positions[index];step,length=find_mic(raw,cell,pbc=True)
        if length>=.5*shortest-1e-6:raise ValueError('Sampled step not proven uniquely short; winding ambiguous')
        fractional=(raw-step)@inverse;integer=np.rint(fractional).astype(int)
        if np.linalg.norm((fractional-integer)@cell)>1e-7:raise ValueError('Invalid step lattice image')
        net+=step;image_sum+=integer
        steps.append(dict(continuous_displacement_A=step.tolist(),length_A=float(length),raw_minus_continuous_lattice_image=integer.tolist()))
    raw=images[-1].positions[index]-first.positions[index]
    if not np.allclose(raw-net,image_sum@cell,atol=1e-7,rtol=0):raise ValueError('Endpoint image accounting failed')
    return dict(continuous_net_displacement_A=net.tolist(),raw_endpoint_difference_A=raw.tolist(),
        raw_endpoint_minus_continuous_lattice_image=image_sum.tolist(),shortest_nonzero_cell_translation_A=shortest,
        all_steps_strictly_below_half_shortest_lattice_translation=True,steps=steps)
