"""Screen equal-composition LiF/Li3N topologies with an explicit outer layer."""
import hashlib
import json

import numpy as np
from scipy.ndimage import label
from scipy.optimize import brentq

from compare_sei_3d import ROOT, conductivity, geometry
from evaluate_sei_contact_flux import flux_statistics


SOURCE = ROOT / "results/sei_low_fraction_network_v3"
OUT = ROOT / "results/sei_three_phase_transport_v6"
VOXEL_CM = 5e-7
TERMINAL_ASR = 0.1
OUTER_REFERENCE = 4e-7
OUTER_SEARCH = (1e-9, 1e-3)
INTERFACE_SCENARIOS = {
    "ideal_internal_interfaces": (0.0, 0.0),
    "inner_phase_boundary_only": (0.01, 0.0),
    "inner_outer_boundary_only": (0.0, 0.1),
    "both_boundaries": (0.01, 0.1),
}


def verify_solver():
    phases = np.zeros((6, 3, 3), dtype=np.uint8)
    phases[2:] = 1
    phases[4:] = 2
    field = np.array([1e-7, 1e-6, 2e-6])[phases]
    pairs = {(0, 1): 0.03, (1, 2): .2, (0, 2): 100.}
    result = conductivity(field, 0, phase=phases, interface_pairs_asr=pairs,
                          voxel_cm=VOXEL_CM, terminal_asr=(.1, .2))
    analytic = 2 * VOXEL_CM * sum(1 / k for k in (1e-7, 1e-6, 2e-6)) + .03 + .2 + .1 + .2
    assert np.isclose(6 * VOXEL_CM / result, analytic, rtol=1e-10)
    binary = phases[:4]
    common = conductivity(field[:4], 0, phase=binary, interface_asr=.03, voxel_cm=VOXEL_CM)
    matching = conductivity(field[:4], 0, phase=binary, interface_pairs_asr={(0, 1): .03},
                            voxel_cm=VOXEL_CM)
    assert np.isclose(common, matching, rtol=1e-12)


def analyze(mask, sigmas, nominal_current, budget):
    inner = np.where(mask, sigmas["beta_Li3N"]["sigma_S_cm"], sigmas["LiF"]["sigma_S_cm"])
    outer_shape = (4, *mask.shape[1:])
    film_phases = np.concatenate((mask, np.full(outer_shape, 2, dtype=np.uint8)))
    patch = np.zeros(mask.shape[1:], dtype=bool)
    patch[:8, :8] = True
    components, _ = label(mask)
    percolates = bool(np.any(np.intersect1d(components[0], components[-1]) > 0))
    results = []
    for scenario, (inner_asr, layer_asr) in INTERFACE_SCENARIOS.items():
        pairs = {(0, 1): inner_asr, (0, 2): layer_asr, (1, 2): layer_asr}
        for obstructed in (False, True):
            contact = np.where(patch & obstructed, np.inf, TERMINAL_ASR)

            def solve(outer_sigma, flux=False):
                field = np.concatenate((inner, np.full(outer_shape, outer_sigma)))
                return conductivity(field, 0, phase=film_phases, interface_pairs_asr=pairs,
                                    voxel_cm=VOXEL_CM, terminal_asr=(contact, TERMINAL_ASR),
                                    return_flux=flux)

            film_thickness = film_phases.shape[0] * VOXEL_CM
            conductivity_ref, inlet, outlet = solve(OUTER_REFERENCE, flux=True)
            if obstructed and np.any(inlet[patch]):
                raise ValueError("Current is nonzero at blocked contacts")
            reference_asr = film_thickness / conductivity_ref

            def residual(log_sigma):
                return film_thickness / solve(np.exp(log_sigma)) - budget

            lo, hi = np.log(OUTER_SEARCH)
            low_residual, high_residual = residual(lo), residual(hi)
            assert low_residual >= high_residual - 1e-6
            minimum = None
            if high_residual <= 0:
                minimum = OUTER_SEARCH[0] if low_residual <= 0 else float(np.exp(brentq(residual, lo, hi)))
            results.append(dict(scenario=scenario, blocked_li_contact=obstructed,
                                inner_LiF_Li3N_local_ASR=inner_asr, inner_outer_local_ASR=layer_asr,
                                film_ASR_at_reference=reference_asr,
                                under_budget_at_reference=reference_asr <= budget,
                                minimum_outer_sigma_in_search_S_cm=minimum,
                                film_ASR_at_outer_search_max=high_residual + budget,
                                Li_side_at_reference=flux_statistics(inlet, nominal_current),
                                electrolyte_side_at_reference=flux_statistics(outlet, nominal_current)))
    return dict(inner_nitride_fraction=float(mask.mean()), nitride_thickness_percolates=percolates,
                scenarios=results)


def widen_bridge_contacts(bridge):
    """Add symmetric wider contacts and retain the two middle-plane bridges."""
    z, y, x = np.indices(bridge.shape)
    local_x, local_y = x % 8, y % 8
    widened = (local_x >= 2) & (local_x < 5) & (local_y >= 2) & (local_y < 5)
    transitions = ((z == 5) | (z == 10)) & (local_x == 4) & (local_y == 3)
    return bridge | (widened & ((z < 5) | (z >= 11))) | transitions


def main():
    verify_solver()
    source = (SOURCE / "summary.json").read_bytes()
    transport = json.loads(source)
    target = json.loads((ROOT / "config/sei_inverse_targets_v1.json").read_bytes())
    current = target["current_density_mA_cm2"]
    budget = target["sei_polarization_budget_mV"] / current
    geometries = geometry(16, seed=17)
    bridge = SOURCE / "two_axis_bridge_2.npz"
    with np.load(bridge, allow_pickle=False) as saved:
        lower_fraction = saved["phase_index_zyx"].astype(bool)
    geometries["two_axis_bridge_wide_contacts"] = widen_bridge_contacts(lower_fraction)
    assert all(mask.mean() == .125 for mask in geometries.values())
    geometries["two_axis_bridge_2_lower_fraction_comparison"] = lower_fraction
    OUT.mkdir(exist_ok=True)
    results = {}
    for name, mask in geometries.items():
        np.savez_compressed(OUT / f"{name}.npz", phase_index_zyx=mask.astype(np.uint8))
        results[name] = analyze(mask, transport["literature"], current, budget)
        both = [r for r in results[name]["scenarios"] if r["scenario"] == "both_boundaries"]
        assert both[0]["film_ASR_at_reference"] <= both[1]["film_ASR_at_reference"] + 1e-6
        print(name, results[name]["nitride_thickness_percolates"],
              [round(r["film_ASR_at_reference"], 6) for r in both],
              [r["minimum_outer_sigma_in_search_S_cm"] for r in both])
    report = dict(inputs_sha256=hashlib.sha256(source).hexdigest(),
                  source_bridge_sha256=hashlib.sha256(bridge.read_bytes()).hexdigest(),
                  phase_conductivity_inputs=transport["literature"], temperature_K=target["temperature_K"],
                  inner_nm=80, outer_nm=20, voxel_nm=5, current_mA_cm2=current,
                  budget_ASR_ohm_cm2=budget, local_terminal_ASR_per_face_ohm_cm2=TERMINAL_ASR,
                  blocked_patch_fraction=.25, outer_reference_sigma_S_cm=OUTER_REFERENCE,
                  outer_search_sigma_S_cm=OUTER_SEARCH, results=results,
                  scope="Conditional linear finite-volume transport. Local interface ASRs are assumed; "
                        "phase inputs are literature values under different conditions. Topologies are ideal geometry.")
    (OUT / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")


if __name__ == "__main__":
    main()
