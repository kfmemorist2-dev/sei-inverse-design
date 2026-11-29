"""Local force/free-energy consistency; callers must audit quantum outputs first."""
import numpy as np

def diagnose(points,atom_index=0,direction=(1.,0.,0.),h=.001,limit=.001):
    if not np.isfinite([h,limit]).all() or h<=0 or limit<=0:
        raise ValueError('Positive finite step and prospective force tolerance required')
    if set(points)!={-2*h,-h,0.,h,2*h}:
        raise ValueError('Exactly five distinct symmetric displacement points required')
    vector=np.asarray(direction,float)
    if vector.shape!=(3,) or not np.isfinite(vector).all() or abs(np.linalg.norm(vector)-1)>1e-12:
        raise ValueError('Explicit unit Cartesian displacement direction required')
    energies={}
    shape=None
    for offset,row in points.items():
        e=float(row['free_energy_eV']);forces=np.asarray(row['forces_eV_A'],float)
        if not np.isfinite(e) or forces.ndim!=2 or forces.shape[1]!=3 or not np.isfinite(forces).all():
            raise ValueError('Finite actual free energies and Cartesian forces required')
        if shape is None:shape=forces.shape
        if shape!=forces.shape:raise ValueError('Atomic force-array identities differ')
        energies[offset]=e
    if not 0<=atom_index<shape[0]:raise ValueError('Invalid explicit displaced atom')
    analytic=float(np.asarray(points[0.]['forces_eV_A'])[atom_index]@vector)
    # Forces are minus the gradient of the force-conjugate free energy.
    fine=-(energies[h]-energies[-h])/(2*h)
    coarse=-(energies[2*h]-energies[-2*h])/(4*h)
    fourth=(4*fine-coarse)/3
    errors=[abs(fine-analytic),abs(coarse-analytic),abs(fourth-analytic)]
    span=abs(fine-coarse)
    return dict(analytic_force_component_eV_A=analytic,
                free_energy_central_force_h_eV_A=fine,
                free_energy_central_force_2h_eV_A=coarse,
                free_energy_Richardson_force_eV_A=fourth,
                absolute_force_errors_eV_A=errors,
                finite_difference_range_difference_eV_A=span,
                force_limit_eV_A=limit,displacement_h_A=h,
                energy_semantics='actual VASP e_fr_energy; not an E0 derivative',
                sampled_local_consistency_passed=bool(max(errors)<=limit and span<=limit),
                CPU_GPU_parity_gate_overridden=False,
                native_HSE_workflow_certified=False,
                full_backend_or_elasticity_certified=False)
