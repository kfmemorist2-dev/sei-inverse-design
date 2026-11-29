"""Distinguish a finite sampled energy span from a resolved interior maximum."""
import numpy as np


def classify_sampled_profile(energies,tolerance_eV=1e-6):
    values=np.asarray(energies,float)
    if values.ndim!=1 or len(values)<3 or not np.isfinite(values).all() or tolerance_eV<=0:raise ValueError('Invalid sampled NEB profile')
    highest=float(values.max());endpoint_highest=float(max(values[0],values[-1]));interior_highest=float(max(values[1:-1]))
    interior_resolved=interior_highest>endpoint_highest+tolerance_eV
    return dict(finite_sampled_chain_forward_energy_span_eV=float(highest-values[0]),
                finite_sampled_chain_reverse_energy_span_eV=float(highest-values[-1]),
                highest_sampled_image_indices=[int(i) for i,x in enumerate(values) if highest-x<=tolerance_eV],
                sample_energy_resolution_eV=tolerance_eV,positive_interior_energy_maximum_resolved=bool(interior_resolved),
                endpoint_is_a_highest_sample=bool(highest-endpoint_highest<=tolerance_eV),
                endpoint_local_minima_proven=False,transition_state_Hessian_verified=False,
                zero_activation_energy_proven=False,barrierless_transport_proven=False,
                interpretation='specified_path_pilot_with_interior_energy_maximum' if interior_resolved else 'finite_sampled_energy_span_only_no_resolved_positive_interior_maximum')
