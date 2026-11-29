"""Precision of a specified shallow energy direction, distinct from phase stability."""
import numpy as np

def centered_curvature(rows,amplitude,odd_limit):
    by_a={r['amplitude_A']:r for r in rows}
    if len(by_a)!=3 or set(by_a)!={-amplitude,0.,amplitude} or amplitude<=0:raise ValueError('Exactly center and two finite opposite displacements required')
    minus,center,plus=[by_a[a] for a in [-amplitude,0.,amplitude]]
    if not np.isfinite([[r['energy_eV'],r['projected_force_eV_A']] for r in [minus,center,plus]]).all():raise ValueError('Finite actual energy and projected force required')
    de_minus=minus['energy_eV']-center['energy_eV'];de_plus=plus['energy_eV']-center['energy_eV']
    ke=(de_plus+de_minus)/amplitude**2
    kf=-(plus['projected_force_eV_A']-minus['projected_force_eV_A'])/(2*amplitude)
    odd=(plus['energy_eV']-minus['energy_eV'])/2
    outward=plus['projected_force_eV_A']>0 and minus['projected_force_eV_A']<0
    corroborated=bool(ke<0 and kf<0 and de_minus<0 and de_plus<0 and outward and abs(odd)<=odd_limit)
    return dict(energy_curvature_eV_A2=ke,force_curvature_eV_A2=kf,minus_delta_E_eV=de_minus,plus_delta_E_eV=de_plus,
        energy_odd_component_eV=odd,outward_forces=bool(outward),negative_direction_corroborated=corroborated)

def assess_curvature_precision(scans,metadata):
    expected={'reference','cutoff','kfine','joint'}
    if set(scans)!=expected:raise ValueError('Fresh reference, cutoff, kfine and joint settings all required')
    values={name:centered_curvature(rows,metadata['source_amplitude_A'],metadata['energy_odd_component_limit_eV']) for name,rows in scans.items()}
    rel_limit=metadata['curvature_relative_limit'];absolute=metadata['curvature_absolute_limit_eV_A2'];comparisons=[]
    main=dict(energy_curvature_eV_A2=metadata['reference_energy_curvature_eV_A2'],force_curvature_eV_A2=metadata['reference_force_curvature_eV_A2'])
    ref=values['reference']
    for label,other in [('source_main_backend',main),*[(k,v) for k,v in values.items() if k!='reference']]:
        differences={key:abs(other[key]-ref[key]) for key in main}
        ratios={key:differences[key]/max(abs(ref[key]),1e-30) for key in main}
        comparisons.append(dict(setting=label,absolute_curvature_changes_eV_A2=differences,relative_curvature_changes=ratios,
            accepted=bool(all(differences[k]<=absolute and ratios[k]<=rel_limit for k in main))))
    accepted=bool(all(r['negative_direction_corroborated'] for r in values.values()) and all(r['accepted'] for r in comparisons))
    return dict(scans=values,comparisons=comparisons,precision_curvature_accepted=accepted,
        stable_phase_proven=False,full_phonon_stability_verified=False,finite_temperature_stability_verified=False)
