"""Refine the contact-resistance threshold without changing the physical mask."""

import json

import numpy as np

from screen_carbonate_intact_outer_contact import OUT as BASELINE, contact_asr, find_limit
from screen_ternary_carbonate_joint import OUT as JOINT
from screen_ternary_carbonate_local_stress import read_mask
from screen_ternary_carbonate_texture import MASK_DIR, OUT as TEXTURE, ROOT, sha


OUT = ROOT / "results/ternary_carbonate_contact_grid_audit_v1.json"
SIGMA_OUTER = 1e-6


def main():
    upstream = json.loads(BASELINE.read_bytes())
    for name, digest in upstream["source_hashes"].items():
        if sha(ROOT / name) != digest:
            raise ValueError(f"Changed upstream input: {name}")
    joint = json.loads(JOINT.read_bytes())
    conditions = joint["scenario_conditions"]
    inner_cm, outer_cm = (conditions[k] * 1e-7 for k in ("inner_nm", "outer_nm"))
    budget = conditions["film_budget_ohm_cm2"]
    other = conditions["assumed_sum_contact_ASR_ohm_cm2"]
    outer_screen = json.loads((ROOT / "results/ternary_carbonate_outer_electronic_leakage_v1/summary.json").read_bytes())
    carbonate_sigma = outer_screen["assumed_carbonate_fast_ionic_sigma_S_cm"]
    geometry = MASK_DIR / "comparison.json"
    designs = {row["id"]: row for row in json.loads(geometry.read_bytes())["designs"]}
    textures = {(r["placement_mask"], r["texture"]): r["local_carbonate_sigma_ratio_zyx"]
                for r in json.loads(TEXTURE.read_bytes())["results"]}
    results = []
    baseline = {r["candidate"]: r for r in upstream["rows"] if r["intact_outer_ionic_sigma_S_cm"] == SIGMA_OUTER}
    for case in joint["scenario_pareto_ids"]:
        design, texture = case.split("/")
        ion_background = np.repeat(np.asarray(joint["assumed_LiF_beta_sigma_S_cm"])[:, None], 3, axis=1)
        phase_sigma = np.vstack((ion_background, carbonate_sigma * np.asarray(textures.get((design, texture), [1.] * 3))))
        summary = []
        for grid in ((16, 32, 48, 64) if design == "binary_columns" else (16, 32)):
            asr = contact_asr(read_mask(designs[design], grid), inner_cm, outer_cm, phase_sigma,
                              SIGMA_OUTER, other, iterative=True)
            row = find_limit(asr, budget)
            if grid == 16:
                for key in ("zero_local_contact_ASR_ohm_cm2", "max_local_ASR_each_contact_ohm_cm2"):
                    if not np.isclose(row[key], baseline[case][key], atol=2e-8, rtol=0):
                        raise ValueError("Iterative solver failed to reproduce the direct solution")
            summary.append(dict(inner_grid=grid, **row))
            print(case, grid, row["max_local_ASR_each_contact_ohm_cm2"], flush=True)
        results.append(dict(candidate=case, grids=summary))
    report = dict(
        scope="Fixed physical masks, explicit outer-layer current spreading, and matched local ASR on both "
              "beta-Li3N interfaces. Grid refinement only; ionic and electronic material coefficients remain scenarios.",
        source_baseline_sha256=sha(BASELINE), intact_outer_ionic_sigma_S_cm=SIGMA_OUTER,
        film_ASR_budget_ohm_cm2=budget, results=results, continuum_limit_verified=False,
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
