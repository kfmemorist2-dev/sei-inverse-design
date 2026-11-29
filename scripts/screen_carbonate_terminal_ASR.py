"""Solve local β-Li3N contact resistance limits on the scenario shortlist."""

import json

import numpy as np
from scipy.optimize import brentq

from compare_sei_3d import conductivity
from screen_ternary_carbonate_joint import OUT as JOINT
from screen_ternary_carbonate_local_stress import read_mask
from screen_ternary_carbonate_texture import MASK_DIR, OUT as TEXTURE, ROOT, sha


OUT = ROOT / "results/ternary_carbonate_terminal_ASR_v1.json"


def ceiling(asr, budget):
    zero = asr(0.)
    if zero >= budget:
        raise ValueError("Selected candidate lacks a feasible zero-contact-resistance reference")
    high = budget
    at_high = asr(high)
    if at_high <= budget:
        return dict(zero_local_ASR_film_ASR_ohm_cm2=zero, upper_bracket_local_ASR_ohm_cm2=high,
                    film_ASR_at_upper_bracket_ohm_cm2=at_high, threshold_ohm_cm2_local_area=None)
    threshold = brentq(lambda local: asr(local) - budget, 0., high, xtol=1e-9)
    result = asr(threshold)
    before, after = asr(threshold * .99), asr(threshold * 1.01)
    if abs(result - budget) > 1e-6 or not before < budget < after:
        raise ValueError("Local contact threshold failed bracket verification")
    return dict(zero_local_ASR_film_ASR_ohm_cm2=zero, threshold_ohm_cm2_local_area=threshold,
                film_ASR_at_threshold_ohm_cm2=result, film_ASR_at_99_percent_ohm_cm2=before,
                film_ASR_at_101_percent_ohm_cm2=after)


def main():
    joint = json.loads(JOINT.read_bytes())
    geometry_file = MASK_DIR / "comparison.json"
    for path in (geometry_file, TEXTURE):
        if sha(path) != joint["source_hashes"][path.relative_to(ROOT).as_posix()]:
            raise ValueError("Inputs differ from the initial joint screen")
    geometry = {r["id"]: r for r in json.loads(geometry_file.read_bytes())["designs"]}
    ratios = {(r["placement_mask"], r["texture"]): r["local_carbonate_sigma_ratio_zyx"]
              for r in json.loads(TEXTURE.read_bytes())["results"]}
    conditions = joint["scenario_conditions"]
    thickness = conditions["inner_nm"] * 1e-7
    outer_asr = conditions["outer_nm"] * 1e-7 / conditions["assumed_outer_sigma_S_cm"]
    other_contacts = conditions["assumed_sum_contact_ASR_ohm_cm2"]
    budget = conditions["film_budget_ohm_cm2"]
    sigma_lif, sigma_beta = joint["assumed_LiF_beta_sigma_S_cm"]
    scale = min(joint["carbonate_fast_sigma_S_cm"])
    selected = set(joint["scenario_pareto_ids"])
    result = []
    for row in joint["cases"]:
        if row["id"] not in selected:
            continue
        name, texture = row["id"].split("/")
        mask = read_mask(geometry[name])
        phases = np.array([[sigma_lif] * 3, [sigma_beta] * 3,
                           np.asarray(ratios.get((name, texture), [1.] * 3)) * scale])
        field = phases[mask]
        lower, upper = (mask[face] == 1 for face in (0, -1))
        if not lower.any() or not upper.any():
            raise ValueError("Expected exposed β-Li3N on both film faces")
        voxel = thickness / mask.shape[0]
        offsets = {
            "beta_bottom_only": (lower, np.zeros_like(upper)),
            "beta_top_only": (np.zeros_like(lower), upper),
            "beta_both_faces_same_local_ASR": (lower, upper),
        }
        zero = outer_asr + other_contacts + thickness / conductivity(field, 0)
        if not np.isclose(zero, row["film_ASR_ohm_cm2"][0], atol=1e-8, rtol=0):
            raise ValueError("Zero-resistance case failed to reproduce screened film ASR")
        boundaries = {}
        for key, (lo, hi) in offsets.items():
            def asr(local):
                effective = conductivity(field, 0, voxel_cm=voxel, terminal_asr=(local * lo, local * hi))
                return outer_asr + other_contacts + thickness / effective

            boundaries[key] = ceiling(asr, budget)
        if name == "binary_columns":
            # Suppress lateral phase exchange only for the independent-channel reference.
            beta_area = lower.mean()
            target_inner_sigma = thickness / (budget - outer_asr - other_contacts)
            beta_channel_sigma = (target_inner_sigma - (1 - beta_area) * sigma_lif) / beta_area
            analytic = thickness * (1 / beta_channel_sigma - 1 / sigma_beta) / 2
            isolated = conductivity(field, 0, phase=mask, interface_pairs_asr={(0, 1): 1e9},
                                    voxel_cm=voxel, terminal_asr=(analytic * lower, analytic * upper))
            if not np.isclose(outer_asr + other_contacts + thickness / isolated, budget, atol=1e-5, rtol=0):
                raise ValueError("The isolated-column check disagrees with the parallel-channel formula")
        result.append(dict(id=row["id"], beta_face_area_fraction_bottom_top=[float(lower.mean()), float(upper.mean())],
                           contact_cases=boundaries))
    if len(result) != len(selected):
        raise ValueError("Incomplete shortlist coverage")
    report = dict(
        scope="Conditional limits for an additional, phase-selective contact ASR per local beta-Li3N area. "
              "The film retains the assumed outer-layer resistance and other contacts. "
              "Positive conductance and passive-network monotonicity make the lowest sampled carbonate "
              "conductivity the worst case for fixed contact settings. No contact measurement is implied.",
        source_joint_sha256=sha(JOINT), source_geometry_sha256=sha(geometry_file),
        assumed_other_contact_ASR_ohm_cm2_film_area=other_contacts,
        assumed_outer_ASR_ohm_cm2_film_area=outer_asr,
        worst_sampled_carbonate_fast_axis_sigma_S_cm=scale,
        film_ASR_budget_ohm_cm2=budget, cases=result, measured_local_contact_ASR_ohm_cm2=None,
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in result:
        print(row["id"], [value["threshold_ohm_cm2_local_area"] for value in row["contact_cases"].values()])


if __name__ == "__main__":
    main()
