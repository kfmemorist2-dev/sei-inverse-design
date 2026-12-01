"""Numerical gates for periodic stress derivatives, including shear and all atoms."""
import numpy as np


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
