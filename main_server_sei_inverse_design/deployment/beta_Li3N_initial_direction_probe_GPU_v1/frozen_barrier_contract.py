"""Phase-specific frozen energy differences, never a new optimized barrier."""
import math


def summarize_pairs(records,expected_records,target_eV,original_barrier_eV,cached_reference_eV=None):
    if not math.isfinite(target_eV) or target_eV<=0:raise ValueError('Explicit positive finite phase-specific target required')
    if not math.isfinite(original_barrier_eV) or original_barrier_eV<0:raise ValueError('Finite nonnegative original path barrier required')
    if cached_reference_eV is not None and not math.isfinite(cached_reference_eV):raise ValueError('Finite cached source reference required')
    expected={r['endpoint']:r for r in expected_records}
    if not expected:raise ValueError('No expected frozen calculations')
    if set(records)-set(expected):raise ValueError('Foreign frozen calculation')
    if any(not math.isfinite(row['energy_eV']) for row in records.values()):raise ValueError('Nonfinite frozen energy')
    groups={}
    for label,spec in expected.items():
        if spec['geometry'] not in ['initial','saddle']:raise ValueError('Unknown frozen geometry role')
        group=groups.setdefault(spec['setting'],{})
        if spec['geometry'] in group:raise ValueError('Duplicate geometry in numerical setting')
        group[spec['geometry']]=label
    differences={}
    for setting,points in groups.items():
        if set(points)=={'initial','saddle'} and all(label in records for label in points.values()):
            differences[setting]=records[points['saddle']]['energy_eV']-records[points['initial']]['energy_eV']
    if 'reference' in groups:
        reference=differences.get('reference');mode='fresh_same_geometry_reference'
    else:
        if cached_reference_eV is None:raise ValueError('No fresh reference: an explicitly verified cached source is required')
        reference=cached_reference_eV;mode='cached_original_trajectory_reference'
    checks=[]
    for setting in groups:
        if setting=='reference':continue
        value=differences.get(setting)
        change=value-reference if value is not None and reference is not None else None
        checks.append(dict(setting=setting,frozen_saddle_minus_initial_eV=value,change_from_reference_eV=change,
            accepted_frozen_difference=change is not None and abs(change)<=target_eV))
    missing=sorted(set(expected)-set(records));source_shift=reference-original_barrier_eV if reference is not None else None
    complete=not missing and all(set(points)=={'initial','saddle'} for points in groups.values())
    accepted=complete and bool(checks) and all(r['accepted_frozen_difference'] for r in checks) and source_shift is not None and abs(source_shift)<=target_eV
    return dict(reference_mode=mode,reference_frozen_difference_eV=reference,
        reference_change_from_original_path_eV=source_shift,phase_specific_target_eV=target_eV,
        missing_closed_calls=missing,all_expected_calls_closed=complete,checks=checks,
        frozen_geometry_energy_sensitivity_accepted=bool(accepted),
        reoptimized_NEB_at_stronger_settings=False,stronger_setting_full_path_force_verified=False,
        size_convergence=False,complete_migration_network=False,ionic_conductivity_S_cm=None,
        production_transport_admitted=False,training_admitted=False)
