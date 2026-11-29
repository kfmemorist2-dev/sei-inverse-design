"""Resolve the outer film on the existing jointly matched voxel designs."""

import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from screen_partial_SEI_channel_blockage import sha, solve

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
JOINT = RESULTS / "joint_SEI_voxel_evidence_v1.json"
TARGET = ROOT / "config/sei_inverse_targets_v1.json"
OUT = RESULTS / "joint_SEI_spatial_outer_screen_v1.json"
GEOMETRIES = RESULTS / "sei_expanded_composite_v2"
PRIOR = RESULTS / "ternary_LiF_beta_Li3N_Li2O_v1/comparison.json"


def outer_limit(mask, phase_sigma, conditions, current):
    budget = conditions["film_budget_ohm_cm2"]
    lower, upper = conditions["assumed_outer_sigma_S_cm"], 1e-4

    def evaluate(sigma):
        inputs = dict(conditions, assumed_outer_sigma_S_cm=sigma)
        return solve(mask, phase_sigma, inputs, current, explicit_outer=True)[0]

    reference = evaluate(lower)
    high = evaluate(upper)["film_ASR_ohm_cm2"]
    low = reference["film_ASR_ohm_cm2"]
    if high > low + 1e-8:
        raise ValueError("Expected higher modeled outer conductivity to reduce ASR")
    sigma = None
    if low > budget >= high:
        sigma = 10 ** brentq(lambda val: evaluate(10**val)["film_ASR_ohm_cm2"] - budget,
                              np.log10(lower), np.log10(upper), xtol=1e-7)
        if abs(evaluate(sigma)["film_ASR_ohm_cm2"] - budget) > 1e-4:
            raise ValueError("The calculated conductivity threshold did not reclose the budget")
    return dict(
        assumed_sum_contact_ASR_ohm_cm2=conditions["assumed_sum_contact_ASR_ohm_cm2"],
        sigma_scan_interval_S_cm=[lower, upper], at_reference=reference, ASR_at_upper_sigma_ohm_cm2=high,
        required_outer_sigma_for_budget_S_cm=sigma, any_pass_in_scan=bool(high <= budget),
    )


def main():
    joint = json.loads(JOINT.read_bytes())
    prior = json.loads(PRIOR.read_bytes())
    target = json.loads(TARGET.read_bytes())
    proof = joint["criteria"]
    conditions = prior["test_conditions"]
    current = target["current_density_mA_cm2"]
    budget = target["sei_polarization_budget_mV"] / current
    for key, expected in {
        "inner_nm": proof["inner_thickness_nm"], "outer_nm": proof["hypothetical_outer_thickness_nm"],
        "assumed_outer_sigma_S_cm": proof["reference_outer_sigma_S_cm"],
        "assumed_sum_contact_ASR_ohm_cm2": proof["reference_interface_ASR_ohm_cm2"],
        "film_budget_ohm_cm2": budget,
    }.items():
        if conditions[key] != expected:
            raise ValueError(f"Underlying test conditions differ: {key}")
    phase_sigma = np.array([prior["reference_ionic_inputs"][item]["sigma_S_cm"] for item in ("LiF", "beta_Li3N")])
    rows, refinements = [], []
    for design in joint["designs"]:
        seed = GEOMETRIES / design["voxel_file"]
        if sha(seed) != design["voxel_sha256"]:
            raise ValueError("Changed geometry evidence")
        with np.load(seed, allow_pickle=False) as source:
            mask = source["phase_index_zyx"]
            assert source["labels"].tolist() == ["LiF", "Li3N_scenario"]
        assert mask.mean() == design["beta_volume_fraction"]
        lumped = solve(mask, phase_sigma, conditions, current, explicit_outer=False)[0]
        if not np.isclose(lumped["film_ASR_ohm_cm2"], design["reference_film_ASR_ohm_cm2"], rtol=1e-8):
            raise ValueError("Lumped control differs from the previously scaled network solution")
        mechanics = design["E_z_GPa"] >= target["inner_min_GPa"]
        through = design["finite_face_connectivity_xyz"]["z"]
        ref = outer_limit(mask, phase_sigma, conditions, current)
        row = dict(
            design_id=design["design_id"], topology=design["topology"], voxel_file=design["voxel_file"],
            voxel_sha256=design["voxel_sha256"], beta_volume_fraction=design["beta_volume_fraction"],
            inner_E_z_GPa=design["E_z_GPa"], beta_through_connectivity=through,
            lumped_film_ASR_ohm_cm2=lumped["film_ASR_ohm_cm2"], explicit_outer=ref,
            meets_geometry_and_stiffness_screens=bool(mechanics and through),
            meets_reference_modeled_screens=bool(mechanics and through and ref["at_reference"]["budget_pass"]),
        )
        rows.append(row)
        if row["meets_geometry_and_stiffness_screens"] and row["beta_volume_fraction"] == .125:
            dense = mask.repeat(2, axis=0).repeat(2, axis=1).repeat(2, axis=2)
            refinements.append(dict(
                design_id=design["design_id"], topology=design["topology"], grid=list(dense.shape),
                at_reference_contact=outer_limit(dense, phase_sigma, conditions, current),
                with_idealized_zero_terminal_contact=outer_limit(
                    dense, phase_sigma, dict(conditions, assumed_sum_contact_ASR_ohm_cm2=0.), current),
            ))
    if len(rows) != 21 or {row["topology"] for row in refinements} != {"columns", "in_plane_ribbons"}:
        raise ValueError("The joint geometry coverage changed")
    summary = Counter(row["beta_volume_fraction"] for row in rows if row["meets_reference_modeled_screens"])
    result = dict(
        sources={path.relative_to(ROOT).as_posix(): sha(path) for path in (JOINT, TARGET, PRIOR)},
        conditions=conditions, modeled_li_f_and_beta_sigma_S_cm=phase_sigma.tolist(),
        designs=rows, nominal_fraction_refinements=refinements, passing_at_current_reference_by_beta_fraction=summary,
        total_reference_model_pass_count=sum(summary.values()), fully_qualified_count=0,
        scope="Identical inner masks and pre-existing bonded elastic models. The outer layer is spatially "
              "resolved and contact ASR is attached to the terminals. Conductivities and interfacial "
              "resistances are scenario inputs. Electronic leakage and mechanical damage are unresolved.",
    )
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(dict(passing_by_fraction=summary, nominal_fraction_refinements=refinements)))


if __name__ == "__main__":
    main()
