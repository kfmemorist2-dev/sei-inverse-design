"""Keep reaction witnesses distinct from a complete equilibrium-hull claim."""
import math
from analyze_Li_contact import balance,formula_counts

METHOD='PBE_PAW54_scalar_relativistic_no_SOC'


def reaction_witness(reaction,energies):
    if any(not math.isfinite(float(n)) or n<=0 for side in ['reactants','products'] for n in reaction[side].values()):
        raise ValueError('Finite positive stoichiometric coefficients required')
    balance(reaction)
    mapping={formula:reaction.get('phase_references',{}).get(formula,formula)
             for formula in set(reaction['reactants'])|set(reaction['products'])}
    missing={}
    for formula,phase in mapping.items():
        row=energies.get(phase)
        if not row or not row.get('energy_reference_accepted'):
            missing[phase]='independent_reference_not_yet_accepted';continue
        if row['chemical_formula']!=formula:raise ValueError('Reference phase formula differs')
        if not math.isfinite(row['energy_eV_formula']) or not math.isfinite(row['numerical_target_eV_atom']) or row['numerical_target_eV_atom']<=0:
            raise ValueError('Finite energy and positive numerical target required')
        if row['method']!=METHOD:raise ValueError('Raw scalar PBE/PAW54 energy contract differs')
        if reaction.get('must_use_strict_geometry') and not row.get('strict_geometry_gate_passed'):
            missing[phase]='strict_geometry_gate_not_passed'
    scope=dict(global_thermodynamic_stability_proven=False,full_interface_stability_validated=False,
        candidate_pool_complete=False,total_uncertainty_eV=None,
        limitation='Chosen 0K E0 reaction only. No kinetic, entropy/ZPE, complete phase-hull, or electronic-passivation claim.')
    if missing:return dict(**reaction,status='missing_validated_reference',missing=missing,delta_E_eV_reaction=None,**scope)
    paw={}
    for phase in mapping.values():
        for species,digest in energies[phase]['paw_sha256'].items():
            if species in paw and paw[species]!=digest:raise ValueError('Actual PAW hash mismatch: '+species)
            paw[species]=digest
    delta=0.;target=0.
    for side,sign in [('reactants',-1),('products',1)]:
        for formula,coefficient in reaction[side].items():
            row=energies[mapping[formula]]
            delta+=sign*coefficient*row['energy_eV_formula']
            target+=coefficient*sum(formula_counts(formula).values())*row['numerical_target_eV_atom']
    negative=delta < -target
    interpretation=('downhill_chosen_reaction_screen' if negative else
        'numerically_small_candidate_difference' if abs(delta)<=target else 'chosen_route_uphill_global_stability_unresolved')
    return dict(**reaction,status='independent_0K_reaction_witness_screen',delta_E_eV_reaction=delta,
        negative_reduction_witness=negative,interpretation=interpretation,
        summed_numerical_convergence_target_eV=target,numerical_target_is_rigorous_error_bound=False,
        energy_phase_mapping=mapping,actual_common_PAW_hashes=paw,missing={},**scope)
