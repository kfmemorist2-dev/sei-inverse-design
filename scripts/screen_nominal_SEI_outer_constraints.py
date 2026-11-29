"""Quantify outer-film requirements for both nominal 12.5% SEI textures."""

import json
from pathlib import Path

import numpy as np

from screen_SEI_outer_thickness import DUAL, PARTITIONS, SIGMA_BOUNDS, THICKNESSES, evaluate, sha, threshold

ROOT = Path(__file__).resolve().parents[1]
JOINT = ROOT / "results/joint_SEI_spatial_outer_screen_v1.json"
GEOMETORIES = ROOT / "results/sei_expanded_composite_v2"
OUT = ROOT / "results/nominal_SEI_outer_constraints_v1.json"


def main():
    joint = json.loads(JOINT.read_bytes())
    leakage = json.loads(DUAL.read_bytes())
    conditions = joint["conditions"]
    inner_nm = conditions["inner_nm"]
    budget = conditions["film_budget_ohm_cm2"]
    if budget != leakage["ionic_budget_ohm_cm2"]:
        raise ValueError("Ionic and electronic requirements refer to different design targets")
    if leakage["matched_model_thickness_nm"] != [inner_nm, conditions["outer_nm"]]:
        raise ValueError("Check the reference thickness and electronic test target")
    li_f, nitride = joint["modeled_li_f_and_beta_sigma_S_cm"]
    # The existing solver uses labels 0..2 for possible inner phases and 3
    # for the outer region. Label 2 is absent in this binary phase comparison.
    sigmas = np.array([li_f, nitride, li_f])
    uniform = np.ones((16, 4, 4), dtype=np.uint8)
    for contacts in PARTITIONS.values():
        analytic = inner_nm * 1e-7 / nitride + 20e-7 / SIGMA_BOUNDS[0] + sum(contacts)
        if not np.isclose(evaluate(uniform, 20, sigmas, SIGMA_BOUNDS[0], contacts, inner_nm),
                          analytic, rtol=1e-9):
            raise ValueError("Uniform-layer analytical control failed")
    ceiling_scale = leakage["assumed_max_electronic_current_A_cm2"] / leakage["assumed_electronic_test_bias_V"]
    fix = {row["design_id"]: row for row in joint["nominal_fraction_refinements"]}
    rows = []
    for design in (row for row in joint["designs"] if row["design_id"] in fix):
        voxels = GEOMETORIES / design["voxel_file"]
        if sha(voxels) != design["voxel_sha256"]:
            raise ValueError("Nominal geometry archive differs")
        with np.load(voxels, allow_pickle=False) as data:
            inner = data["phase_index_zyx"]
        if set(np.unique(inner)) != {0, 1} or inner.mean() != .125:
            raise ValueError("The nominal scenario requires a binary 12.5% mask")
        inner = inner.repeat(2, axis=0).repeat(2, axis=1).repeat(2, axis=2)
        for thickness in THICKNESSES:
            ceiling = ceiling_scale * thickness * 1e-7
            for case, contacts in PARTITIONS.items():
                result = threshold(inner, thickness, sigmas, contacts, inner_nm, budget)
                floor = result["outer_ionic_sigma_threshold_S_cm"]
                if thickness == 20 and case == "split_external_terminals":
                    previous = fix[design["design_id"]]["at_reference_contact"]
                    if not np.isclose(floor, previous["required_outer_sigma_for_budget_S_cm"], rtol=1e-6):
                        raise ValueError("Reference 20 nm split-terminal calculation does not reproduce")
                rows.append(dict(
                    design_id=design["design_id"], topology=design["topology"], mask_sha256=sha(voxels),
                    inner_E_z_GPa=design["inner_E_z_GPa"], outer_nm=thickness, local_ASR_case=case,
                    local_ASR_li_inner_outer_electrolyte_ohm_cm2=contacts,
                    sufficient_continuous_outer_electronic_sigma_ceiling_S_cm=ceiling,
                    implied_minimum_ratio_of_separately_required_conductivities=floor / ceiling if floor else None,
                    **result,
                ))
    if len(rows) != 2 * len(THICKNESSES) * len(PARTITIONS):
        raise ValueError("Incomplete nominal geometry and interface-location matrix")
    report = dict(
        source_joint_screen_sha256=sha(JOINT), source_electronic_target_sha256=sha(DUAL),
        inner_nm=inner_nm, beta_volume_fraction=.125, ionic_ASR_budget_ohm_cm2=budget,
        electronic_leakage_A_cm2=leakage["assumed_max_electronic_current_A_cm2"],
        electronic_test_bias_V=leakage["assumed_electronic_test_bias_V"], ionic_scan_bounds_S_cm=SIGMA_BOUNDS,
        scope="Ionic finite-volume thresholds and a separate sufficient electronic ceiling assuming a "
              "continuous Ohmic outer phase with no bypass. Equal local interface ASR inputs at different "
              "locations need not produce equal apparent film resistance. Mechanical properties refer to "
              "the perfectly bonded inner geometry. No material is qualified.",
        measured_outer_material=None, fully_qualified_count=0, cases=rows,
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in rows:
        if row["outer_nm"] == 20:
            print(row["topology"], row["local_ASR_case"], row["outer_ionic_sigma_threshold_S_cm"],
                  row["implied_minimum_ratio_of_separately_required_conductivities"])


if __name__ == "__main__":
    main()
