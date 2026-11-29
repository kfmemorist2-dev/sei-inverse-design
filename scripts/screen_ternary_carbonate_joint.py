"""Compare SEI topology, elastic stress, and ionic resistance on identical masks."""

import json

import numpy as np

from compare_sei_3d import conductivity
from optimize_sei_composites import pareto
from screen_ternary_carbonate_local_stress import OUT as STRESS_DIR, read_mask
from screen_ternary_carbonate_texture import MASK_DIR, OUT as TEXTURE_RESULT, ROOT, sha
from screen_ternary_oxide_location import spans_thickness


OUT = ROOT / "results/ternary_carbonate_joint_screen_v1.json"


def objectives(row, asr):
    return [-row["E_z_GPa"], row["beta_tension_p95_GPa"], row["beta_shear_p95_GPa"], *asr]


def main():
    geometry = MASK_DIR / "comparison.json"
    stress_file = STRESS_DIR / "local_stress.json"
    spec, stress, texture = (json.loads(p.read_bytes()) for p in (geometry, stress_file, TEXTURE_RESULT))
    digest = sha(geometry)
    if digest != stress["source_geometry_sha256"] or digest != texture["source_geometry_table_sha256"]:
        raise ValueError("The mechanical and transport masks differ")
    stress_rows = {(r["geometry"], r["texture"], r["load"]): r for r in stress["results"]}
    binary = next(row for row in spec["designs"] if row["id"] == "binary_columns")
    scales = texture["results"][0]["scenario_fast_sigma_S_cm"]
    conditions = texture["inherited_assumed_conditions"]
    if conditions != spec["test_conditions"]:
        raise ValueError("The transport scenario changed")
    thickness = conditions["inner_nm"] * 1e-7
    extra_asr = conditions["outer_nm"] * 1e-7 / conditions["assumed_outer_sigma_S_cm"] + conditions["assumed_sum_contact_ASR_ohm_cm2"]
    budget = conditions["film_budget_ohm_cm2"]
    sigma = [spec["reference_ionic_inputs"][p]["sigma_S_cm"] for p in ("LiF", "beta_Li3N")]
    baseline_asr = binary["ionic_sensitivity"]["sampled"][0]["film_ASR_ohm_cm2"]
    cases = texture["results"] + [dict(
        placement_mask=binary["id"], texture="binary_reference", mask_sha256=binary["voxel_sha256"],
        phase_fractions=binary["phase_fractions"], local_carbonate_sigma_ratio_zyx=[1.] * 3,
        scenario_fast_sigma_S_cm=scales, scenario_film_ASR_ohm_cm2=[baseline_asr] * len(scales),
    )]
    geometries = {row["id"]: row for row in spec["designs"]}
    results = []
    for case in cases:
        name, frame = case["placement_mask"], case["texture"]
        entry = geometries[name]
        mask = read_mask(entry)
        tension = stress_rows[(name, frame, "through_thickness_tension")]
        shear = stress_rows[(name, frame, "through_thickness_x_shear")]
        if (any(record["voxel_sha256"] != case["mask_sha256"] for record in (entry, tension, shear))
                or case["scenario_fast_sigma_S_cm"] != scales
                or not np.array_equal(np.bincount(mask.ravel(), minlength=3)/mask.size, case["phase_fractions"])):
            raise ValueError(f"Unmatched geometry, load or scale for {name}/{frame}")
        spans = spans_thickness(mask)
        if spans != entry["beta_spans_thickness"] or not np.isclose(tension["E_z_GPa"], shear["E_z_GPa"], rtol=1e-10):
            raise ValueError("Topology or elastic solve is inconsistent")
        asr, sheet = [], []
        for scale in scales:
            phases = np.vstack((np.repeat(np.asarray(sigma)[:, None], 3, axis=1),
                                scale * np.array(case["local_carbonate_sigma_ratio_zyx"])))
            field = phases[mask]
            through, along_y, along_x = (conductivity(field, axis) for axis in range(3))
            asr.append(thickness / through + extra_asr)
            sheet.append([1 / (thickness * value) for value in (along_x, along_y)])
        if not np.isfinite(asr).all() or not np.isfinite(sheet).all() or any(
            b > a + 1e-6 for a, b in zip(asr, asr[1:])
        ):
            raise ValueError("The transport solution is nonfinite or nonmonotonic")
        results.append(dict(
            id=f"{name}/{frame}", phase_fractions=case["phase_fractions"], beta_spans_thickness=spans,
            E_z_GPa=tension["E_z_GPa"], film_ASR_ohm_cm2=asr, inner_ionic_sheet_resistance_xy_ohm_sq=sheet,
            max_ASR_grid_change_ohm_cm2=float(np.max(np.abs(np.array(asr) - case["scenario_film_ASR_ohm_cm2"]))),
            beta_tension_p95_GPa=tension["regions"]["beta_Li3N"]["von_mises_GPa"]["p95"],
            beta_shear_p95_GPa=shear["regions"]["beta_Li3N"]["von_mises_GPa"]["p95"],
            passes_ASR_at_all_sampled_scales=max(asr) <= budget,
        ))
    eligible = [r for r in results if r["beta_spans_thickness"] and r["passes_ASR_at_all_sampled_scales"]]
    front = pareto(eligible, lambda r: objectives(r, r["film_ASR_ohm_cm2"]))
    report = dict(
        scope="Scenario screening within the enumerated masks. Span means face-connected beta-Li3N. "
              "ASR uses assumed ionic inputs; sheet resistance is modeled for the inner layer. "
              "Elasticity assumes perfect bonding. Stress indicators do not model fracture.",
        phase_order=texture["phase_order"], source_hashes={p.relative_to(ROOT).as_posix(): sha(p)
            for p in (geometry, stress_file, TEXTURE_RESULT)},
        scenario_conditions=conditions, assumed_LiF_beta_sigma_S_cm=sigma, carbonate_fast_sigma_S_cm=scales,
        pareto_objectives=["maximize_E_z", "minimize_beta_tension_p95", "minimize_beta_shear_p95",
                           "minimize_ASR_at_each_sampled_scale"],
        cases=results, eligible_scenario_ids=[r["id"] for r in eligible], scenario_pareto_ids=[r["id"] for r in front],
        absolute_ionic_conductivity_validated=False, electronic_conductivity_S_cm=None,
        fracture_toughness=None, fully_qualified_candidates=[],
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(dict(cases=len(results), eligible=len(eligible), front=report["scenario_pareto_ids"])))


if __name__ == "__main__":
    main()
