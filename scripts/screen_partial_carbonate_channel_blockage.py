"""Enumerate carbonate texture and partial blocking on identical ternary masks."""

import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from screen_partial_SEI_channel_blockage import OUT as BANK, SOURCE, load_mask, oxide_masks, ranges, sha, solve
from screen_ternary_carbonate_texture import OUT as TEXTURE_REPORT, VACANCY, verify_solver


OUT = Path(__file__).resolve().parents[1] / "results/ternary_partial_carbonate_blockage_v1.json"
SCALES = (1e-7, 1e-5)


def refined_outer_requirements(mask, field, conditions, current):
    refined = mask.repeat(2, axis=0).repeat(2, axis=1).repeat(2, axis=2)
    budget = conditions["film_budget_ohm_cm2"]
    floor = conditions["assumed_outer_sigma_S_cm"]
    ceiling = 1e-4
    answers = []
    for contact in (conditions["assumed_sum_contact_ASR_ohm_cm2"], 0.):
        def explicit(log_sigma):
            inputs = dict(conditions, assumed_outer_sigma_S_cm=10**log_sigma,
                          assumed_sum_contact_ASR_ohm_cm2=contact)
            return solve(refined, field, inputs, current, explicit_outer=True)[0]["film_ASR_ohm_cm2"]

        low, high = np.log10([floor, ceiling])
        ref, best = explicit(low), explicit(high)
        if best > ref:
            raise ValueError("The outer layer response must be monotone")
        crossing = None
        if ref > budget >= best:
            root = brentq(lambda val: explicit(val) - budget, low, high, xtol=1e-7)
            if abs(explicit(root) - budget) > 1e-4:
                raise ValueError("Refined budget crossing did not converge")
            crossing = 10 ** root
        answers.append(dict(
            assumed_sum_contact_ASR_ohm_cm2=contact, grid=list(refined.shape),
            outer_sigma_S_cm_range=[floor, ceiling], film_ASR_at_range_ends_ohm_cm2=[ref, best],
            required_outer_sigma_for_budget_S_cm=crossing, any_pass_in_tested_range=bool(best <= budget),
        ))
    return answers


def main():
    verify_solver()
    base_table = SOURCE / "comparison.json"
    base = json.loads(base_table.read_bytes())
    previous = json.loads(TEXTURE_REPORT.read_bytes())
    old = json.loads((BANK / "comparison.json").read_bytes())
    if (sha(base_table) != previous["source_geometry_table_sha256"]
            or sha(base_table) != old["source_model_sha256"]
            or sha(VACANCY) != previous["source_vacancy_scenario_sha256"]):
        raise ValueError("The geometry, oxide control, or vacancy evidence changed")
    archive = BANK / old["voxel_and_flux_archive"]
    if sha(archive) != old["archive_sha256"]:
        raise ValueError("Mask bank differs from original archived geometries")
    conditions = base["test_conditions"]
    if conditions != old["test_conditions"] or conditions != previous["inherited_assumed_conditions"]:
        raise ValueError("The underlying film condition assumptions must match")
    current = old["current_mA_cm2"]
    binary = load_mask(base, "binary_columns")
    background = [base["reference_ionic_inputs"][key]["sigma_S_cm"] for key in ("LiF", "beta_Li3N")]
    background = np.repeat(np.array(background)[:, None], 3, axis=1)
    textures = {row["texture"]: row["local_carbonate_sigma_ratio_zyx"]
                for row in previous["results"] if row["placement_mask"] == "oxide_in_matrix_3"}
    if set(textures) != {"slow_axis_through_film", "fast_axis_through_film"}:
        raise ValueError("Both audited carbonate textures required")
    rows = []
    with np.load(archive, allow_pickle=False) as saved:
        masks = saved["phase_index_zyx"]
    for identifier, blocked, mask in oxide_masks(binary):
        if not np.array_equal(mask, masks[identifier]):
            raise ValueError("The matched masks must have identical periodic voxel geometries")
        for texture, ratios in textures.items():
            ratios = np.array(ratios)
            for scale in SCALES:
                field = np.vstack((background, ratios * scale))
                cases = {boundary: solve(mask, field, conditions, current, explicit_outer=explicit)[0]
                         for boundary, explicit in (("lumped", False), ("spatial", True))}
                rows.append(dict(
                    mask_id=identifier, blocked_columns=blocked, n_blocked=len(blocked),
                    carbonate_texture=texture, carbonate_fast_sigma_assumed_S_cm=scale, **cases,
                ))
    if len(rows) != 256 * len(textures) * len(SCALES):
        raise ValueError("Incomplete blockage/texture scenario matrix")
    counts = Counter(row["mask_id"] for row in rows if row["carbonate_fast_sigma_assumed_S_cm"] == SCALES[0]
                     and row["carbonate_texture"] == "fast_axis_through_film")
    if set(counts) != set(range(256)) or any(count != 1 for count in counts.values()):
        raise ValueError("The bank does not cover every blockage subset")
    # Check the two endpoint masks against the archived 3D carbonate runs.
    for row in rows:
        if row["mask_id"] not in (0, 255):
            continue
        name = "oxide_in_matrix_3" if row["mask_id"] == 0 else "oxide_interrupts_columns_3"
        reference, = [value for value in previous["results"] if value["placement_mask"] == name
                      and value["texture"] == row["carbonate_texture"]]
        j = reference["scenario_fast_sigma_S_cm"].index(row["carbonate_fast_sigma_assumed_S_cm"])
        if not np.isclose(reference["scenario_film_ASR_ohm_cm2"][j], row["lumped"]["film_ASR_ohm_cm2"], rtol=1e-9):
            raise ValueError("End-member film response differs from the archived texture calculation")
    summary = []
    for texture in textures:
        for scale in SCALES:
            scenario = [row for row in rows if row["carbonate_texture"] == texture
                        and row["carbonate_fast_sigma_assumed_S_cm"] == scale]
            for boundary in ("lumped", "spatial"):
                for n_blocked in range(9):
                    group = [row[boundary] for row in scenario if row["n_blocked"] == n_blocked]
                    summary.append(dict(
                        carbonate_texture=texture, carbonate_fast_sigma_assumed_S_cm=scale,
                        boundary_model=boundary, n_blocked=n_blocked, placements=len(group),
                        placements_within_budget=sum(entry["budget_pass"] for entry in group),
                        film_ASR_range_ohm_cm2=ranges(group, "film_ASR_ohm_cm2"),
                        Li_side_peak_flux_range_mA_cm2=ranges(group, "Li_side_flux", "peak_mA_cm2"),
                        effective_Li_side_area_fraction_range=ranges(group, "Li_side_flux", "effective_area_fraction"),
                    ))
    refined = []
    for identifier in (0, 127, 255):
        for texture in textures:
            scale = SCALES[-1]
            field = np.vstack((background, np.array(textures[texture]) * scale))
            refined.append(dict(mask_id=identifier, n_blocked=identifier.bit_count(), carbonate_texture=texture,
                                carbonate_fast_sigma_assumed_S_cm=scale,
                                outer_requirements=refined_outer_requirements(masks[identifier], field, conditions, current)))
    result = dict(
        source_texture_sha256=sha(TEXTURE_REPORT), source_mask_bank_sha256=sha(archive),
        source_partial_control_sha256=sha(BANK / "comparison.json"), phase_order=["LiF", "beta-Li3N", "Li2CO3"],
        phase_fractions=[.828125, .125, .046875], test_conditions=conditions, reference_current_mA_cm2=current,
        scope="Enumerated all subsets of interrupted columns at equal carbonate and nitride volumes. "
              "The lumped and explicit outer layers share the same conductivity and terminal resistance values. "
              "The latter adds resolved spreading and constriction of current. Carbonate absolute conductivity "
              "and relative principal-axis ratios come from separate scenario inputs.",
        physically_measured_conductivity_S_cm=None, electronic_leakage=None, mechanical_damage=None,
        fully_qualified_candidate=None, summary=summary, results=rows, refined_outer_layer_cases=refined,
    )
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in summary:
        print(row["carbonate_texture"], row["carbonate_fast_sigma_assumed_S_cm"], row["boundary_model"],
              row["n_blocked"], row["placements_within_budget"], row["placements"])


if __name__ == "__main__":
    main()
