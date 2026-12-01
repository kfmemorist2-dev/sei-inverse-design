"""Read automatic unshifted Gamma meshes, including the optional omitted shift."""
import math

def unshifted_gamma_mesh(text):
    lines=text.splitlines()
    def fields(index):return lines[index].split('!',1)[0].split('#',1)[0].strip().split()
    if len(lines)<4 or fields(1)!=['0'] or not fields(2) or not fields(2)[0].lower().startswith('g'):raise ValueError('Automatic Gamma mesh required')
    values=fields(3)
    if len(values)!=3:raise ValueError('Exactly three grid dimensions required')
    mesh=[int(v) for v in values]
    if any(v<=0 for v in mesh):raise ValueError('Positive grid dimensions required')
    shift=fields(4) if len(lines)>4 else []
    offset=[float(v) for v in shift] if shift else [0.,0.,0.]
    if len(offset)!=3 or any(not math.isfinite(v) or v!=0 for v in offset):raise ValueError('Explicitly unshifted Gamma convention required')
    return mesh
