"""Finite numerical checks and input definitions for scalar closed-shell Level 1."""
import math
import numpy as np


def gamma_mesh(cell,spacing):
    matrix=np.asarray(cell,float)
    if matrix.shape!=(3,3) or not np.isfinite(matrix).all() or np.linalg.det(matrix)<=0 or not math.isfinite(spacing) or spacing<=0:
        raise ValueError('Finite right-handed cell and positive reciprocal spacing required')
    reciprocal=2*np.pi*np.linalg.inv(matrix).T
    return [max(1,math.ceil(float(np.linalg.norm(v))/spacing)) for v in reciprocal]


def static_difference(a,b,atoms):
    if atoms<=0:raise ValueError('Positive atom count required')
    de=abs(a['energy_eV']-b['energy_eV'])/atoms
    stress=np.asarray(a['stress_GPa'])-np.asarray(b['stress_GPa'])
    if stress.shape!=(3,3) or not np.isfinite(stress).all() or not math.isfinite(de):raise ValueError('Nonfinite or invalid static comparison')
    ds=float(abs(stress).max())
    return dict(energy_eV_atom=de,max_stress_difference_GPa=ds,accepted=de<=.001 and ds<=.05)


def require_GPU_environment(env):
    if not all(env.get(k) for k in ['SLURM_JOB_ID','CUDA_VISIBLE_DEVICES','SEI_VASP_GPU_APPROVAL']):
        raise RuntimeError('Actual Slurm GPU allocation and approved GPU backend required; no CPU fallback')
