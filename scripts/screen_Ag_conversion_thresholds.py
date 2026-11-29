"""Invert the ionic and electronic budgets for matched Ag product geometries."""

import json

import numpy as np
from scipy.optimize import brentq

from compare_sei_3d import conductivity
from screen_Ag_conversion_residue_topology import OUT, sha
from screen_partial_SEI_channel_blockage import OUT as ION_BANK


def crossing(evaluate, target, bracket):
    left, right = bracket
    if (evaluate(left) - target) * (evaluate(right) - target) > 0:
        return None
    root = brentq(lambda x: evaluate(x) - target, left, right, xtol=1e-7)
    if not np.isclose(evaluate(root), target, rtol=1e-7, atol=0):
        raise ValueError("Transport threshold failed replay")
    return 10**root


def main():
    joint_path = OUT / "joint_transport.json"
    joint = json.loads(joint_path.read_bytes())
    original_path = OUT / "comparison.json"
    original = json.loads(original_path.read_bytes())
    voxel = OUT / original["voxel_file"]
    ionic_path = ION_BANK / "comparison.json"
    ionic = json.loads(ionic_path.read_bytes())
    for path, key in ((original_path, "electronic_source_sha256"), (voxel, "voxel_sha256"),
                      (ionic_path, "ionic_assumptions_sha256")):
        if sha(path) != joint[key]:
            raise ValueError(f"Original matched geometry or transport assumptions changed: {path}")
    thickness = sum(original["fixed_film_nm"]) * 1e-7
    terminal = ionic["test_conditions"]["assumed_sum_contact_ASR_ohm_cm2"] / 2
    ref = ionic["scenario_ionic_conductivity_S_cm"]
    current_budget = joint["electronic_budget_A_cm2"]
    base_e = joint["assumed_LiF_electronic_sigma_S_cm"]
    bias = original["assumed_electronic_bias_V"]
    rows = []
    with np.load(voxel, allow_pickle=False) as bank:
        for precursor, record in original["product_cases"].items():
            for model, topology in record["model_scenarios"].items():
                labels = bank[f"{precursor}_{model}"]
                def asr(log_outer):
                    phase = np.array([ref["LiF"], ref["beta_Li3N"], 1e-6, 10**log_outer,
                                      joint["assumed_Ag_ionic_sigma_S_cm"]])
                    sigma = conductivity(phase[labels], 0, voxel_cm=5e-7, terminal_asr=(terminal, terminal))
                    return thickness / sigma

                def current(log_ag):
                    values = np.array([1., 10., 1., .1, 10**log_ag])
                    return conductivity(values[labels], 0) * base_e * bias / thickness

                earlier, = [row for row in joint["rows"] if row["precursor"] == precursor and row["model"] == model
                            and row["Li2S_ionic_sigma_S_cm"] == 1e-6 and row["outer_ionic_sigma_S_cm"] == 1e-5
                            and row["Ag_to_LiF_electron_sigma_contrast"] == 1e6]
                assert np.isclose(asr(-5), earlier["ionic_ASR_ohm_cm2"], rtol=1e-9)
                high_i = current(6)
                assert np.isclose(high_i, earlier["electronic_current_A_cm2"], rtol=1e-9)
                fraction = float(np.all(labels == 4, axis=0).mean())
                if bool(fraction) != topology["metal_spans_full_film"]:
                    raise ValueError("This comparison requires straight spanning metal paths")
                maximum_contrast = crossing(current, current_budget, (2., 6.))
                straight_path_limit = current_budget * thickness / (fraction * bias * base_e) if fraction else None
                if straight_path_limit is not None and (maximum_contrast is None or maximum_contrast > straight_path_limit):
                    raise ValueError("Computed leakage contradicts the parallel straight-metal lower bound")
                rows.append(dict(
                    precursor=precursor, model=model, Ag_spanning_cross_section_fraction=fraction,
                    outer_ionic_sigma_floor_S_cm=crossing(asr, joint["ionic_budget_ohm_cm2"], (-6., -4.)),
                    Ag_to_LiF_electronic_sigma_contrast_at_budget=maximum_contrast,
                    electronic_current_at_highest_test_contrast_A_cm2=high_i,
                    straight_metal_path_necessary_contrast_ceiling=straight_path_limit,
                ))
    assert len(rows) == 8
    report = dict(
        scope="Matched conversion geometries; Li2S ionic conductivity fixed at 1e-6 S/cm and "
              "electronic coefficients varied with the original phase ratios. A missing crossing refers "
              "to the bracket only. No kinetic or material conductivity claim.",
        electronic_contrast_scan_bounds=[1e2, 1e6], ionic_outer_sigma_scan_bounds_S_cm=[1e-6, 1e-4],
        source_joint_sha256=sha(joint_path), rows=rows, qualified_candidates=[],
    )
    (OUT / "joint_transport_thresholds.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in rows:
        print(row)


if __name__ == "__main__":
    main()
