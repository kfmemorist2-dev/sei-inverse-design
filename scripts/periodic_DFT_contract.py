"""Numerical gates for periodic stress derivatives, including shear and all atoms."""
import numpy as np


def verify_static_control_settings(reference,cutoff,fine,cutoff_increment_eV=200,kmesh_factor=1.3):
    """Prevent identical or scientifically different calls masquerading as precision controls."""
    settings=[reference,cutoff,fine]
    if not np.isfinite([cutoff_increment_eV,kmesh_factor]).all() or cutoff_increment_eV<=0 or kmesh_factor<=1:raise ValueError('Strictly stronger finite controls required')
    for row in settings:
        p=row['INCAR'];mesh=np.asarray(row['kmesh'])
        if p.get('IBRION')!=-1 or p.get('NSW')!=0:raise ValueError('Fixed-geometry static controls required')
        if mesh.shape!=(3,) or not np.isfinite(mesh).all() or np.any(mesh<=0) or np.any(mesh!=np.rint(mesh)):raise ValueError('Positive integer mesh required')
        if not row['gamma_centered'] or not np.allclose(row['offset'],[0,0,0],atol=0,rtol=0):raise ValueError('Identical unshifted Gamma convention required')
    p0,p1,p2=[r['INCAR'] for r in settings]
    if not np.isfinite([p['ENCUT'] for p in [p0,p1,p2]]).all() or p0['ENCUT']<=0 or abs(p1['ENCUT']-p0['ENCUT']-cutoff_increment_eV)>1e-8 or p2['ENCUT']!=p0['ENCUT']:raise ValueError('Actual cutoff increment differs')
    other=lambda p:{k:v for k,v in p.items() if k!='ENCUT'}
    if other(p0)!=other(p1) or other(p0)!=other(p2):raise ValueError('Parameters other than cutoff/mesh differ')
    if list(cutoff['kmesh'])!=list(reference['kmesh']) or list(fine['kmesh'])!=[int(np.ceil(v*kmesh_factor)) for v in reference['kmesh']]:raise ValueError('Actual k refinement differs')
    return dict(actual_settings_verified=True,reference_ENCUT_eV=p0['ENCUT'],cutoff_ENCUT_eV=p1['ENCUT'],
        reference_kmesh=list(reference['kmesh']),fine_kmesh=list(fine['kmesh']))


def compare_static(reference, candidate, thresholds):
    f0, f1 = [np.asarray(r['forces_eV_A'], float) for r in (reference,candidate)]
    s0, s1 = [np.asarray(r['stress_VASP_compressive_GPa'], float) for r in (reference,candidate)]
    if f0.shape != f1.shape or f0.ndim != 2 or f0.shape[1] != 3 or s0.shape != (3,3) or s1.shape != (3,3):
        raise ValueError('Comparable force and stress arrays required')
    if not np.isfinite(f0).all() or not np.isfinite(f1).all() or not np.isfinite([s0,s1]).all():
        raise ValueError('Nonfinite DFT derivatives')
    metrics = dict(energy_eV_atom=abs(candidate['energy_eV']-reference['energy_eV'])/len(f0),
        stress_GPa=float(abs(s1-s0).max()),force_difference_eV_A=float(abs(f1-f0).max()))
    metrics['accepted'] = bool(all(metrics[k] <= thresholds[k] for k in metrics))
    return metrics


def assess_relaxed(result, thresholds):
    force = np.asarray(result['forces_eV_A'], float)
    stress = np.asarray(result['stress_VASP_compressive_GPa'], float)
    if force.ndim != 2 or force.shape[1] != 3 or stress.shape != (3,3) or not np.isfinite(force).all() or not np.isfinite(stress).all():
        raise ValueError('Finite force/stress arrays required')
    maximum_force = float(np.linalg.norm(force,axis=1).max())
    maximum_stress = float(abs(stress).max())
    return dict(max_force_eV_A=maximum_force,max_stress_component_GPa=maximum_stress,
        accepted=bool(maximum_force <= thresholds['relaxed_fmax_eV_A'] and
                      maximum_stress <= thresholds['relaxed_stress_component_GPa']))
