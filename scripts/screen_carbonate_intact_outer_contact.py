"""Find ionic contact limits with explicit current spreading in an intact outer layer."""

import json

import numpy as np
from scipy.optimize import brentq

from compare_sei_3d import conductivity
from screen_carbonate_outer_electronic_leakage import OUT as OUTER
from screen_SEI_junction_ASR_limits import solve_voltage
from screen_ternary_carbonate_joint import OUT as JOINT
from screen_ternary_carbonate_local_stress import read_mask
from screen_ternary_carbonate_texture import MASK_DIR, OUT as TEXTURE, ROOT, sha


OUT = ROOT / "results/ternary_carbonate_intact_outer_contact_v1.json"
OUTER_SIGMA = (4e-7, 8e-7, 1e-6, 2e-6, 1e-5)


def find_limit(asr, budget):
    zero = asr(0.)
    if zero > budget:
        return dict(zero_local_contact_ASR_ohm_cm2=zero, max_local_ASR_each_contact_ohm_cm2=None,
                    within_budget_at_zero=False)
    high = 1.
    if asr(high) <= budget:
        raise ValueError("Need to extend the local-resistance bracket")
    limit = brentq(lambda x: asr(x) - budget, 0., high, xtol=1e-9)
    crossing = asr(limit)
    if abs(crossing - budget) > 1e-6:
        raise ValueError("Local resistance crossing failed budget replay")
    return dict(zero_local_contact_ASR_ohm_cm2=zero, max_local_ASR_each_contact_ohm_cm2=limit,
                within_budget_at_zero=True, film_ASR_at_limit_ohm_cm2=crossing)


def contact_asr(inner, inner_cm, outer_cm, inner_phase_sigma, outer_sigma, other_contact, *, iterative=False):
    voxel_cm = inner_cm / inner.shape[0]
    cells = int(round(outer_cm / voxel_cm))
    if not np.isclose(cells * voxel_cm, outer_cm, rtol=1e-12, atol=0):
        raise ValueError("Outer thickness does not match the voxel grid")
    outer = np.full((cells, *inner.shape[1:]), 3, dtype=inner.dtype)
    phases = np.concatenate((inner, outer))
    beta_bottom = inner[0] == 1
    field = np.vstack((inner_phase_sigma, [outer_sigma] * 3))[phases]
    solver_options = {"linear_solver": solve_voltage} if iterative else {}

    def asr(local):
        equivalent = conductivity(
            field, 0, phase=phases, voxel_cm=voxel_cm,
            terminal_asr=(local * beta_bottom, 0.),
            interface_pairs_asr={(1, 3): local},
            **solver_options,
        )
        return other_contact + (inner_cm + outer_cm) / equivalent

    return asr


def main():
    geometry = MASK_DIR / "comparison.json"
    source = OUTER / "summary.json"
    joint, prior = (json.loads(p.read_bytes()) for p in (JOINT, source))
    for path in (geometry, TEXTURE, JOINT):
        if sha(path) != prior["input_hashes"][path.relative_to(ROOT).as_posix()]:
            raise ValueError("Inputs differ from the explicit-outer screen")
    spec = {r["id"]: r for r in json.loads(geometry.read_bytes())["designs"]}
    ratio = {(r["placement_mask"], r["texture"]): r["local_carbonate_sigma_ratio_zyx"]
             for r in json.loads(TEXTURE.read_bytes())["results"]}
    intact = {r["candidate"]: r for r in prior["cases"]
              if r["outer_scenario"] == "intact" and r["beta_electronic_contrast"] == 1.}
    conditions = joint["scenario_conditions"]
    inner_cm = conditions["inner_nm"] * 1e-7
    outer_cm = conditions["outer_nm"] * 1e-7
    budget = conditions["film_budget_ohm_cm2"]
    other_contact = conditions["assumed_sum_contact_ASR_ohm_cm2"]
    carbonate_sigma = prior["assumed_carbonate_fast_ionic_sigma_S_cm"]
    base_sigma = joint["assumed_LiF_beta_sigma_S_cm"]
    rows = []
    grid_check = []
    for case in joint["scenario_pareto_ids"]:
        design, texture = case.split("/")
        inner = read_mask(spec[design])
        inner_phase_sigma = np.vstack((np.repeat(np.asarray(base_sigma)[:, None], 3, axis=1),
                                       np.asarray(ratio.get((design, texture), [1.] * 3)) * carbonate_sigma))
        reference = intact[case]
        for sigma in OUTER_SIGMA:
            asr = contact_asr(inner, inner_cm, outer_cm, inner_phase_sigma, sigma, other_contact)
            result = find_limit(asr, budget)
            if sigma == conditions["assumed_outer_sigma_S_cm"] and not np.isclose(
                reference["ionic_film_ASR_ohm_cm2"], result["zero_local_contact_ASR_ohm_cm2"], rtol=1e-8, atol=0
            ):
                raise ValueError("Zero local resistance did not reproduce the explicit-outer reference")
            rows.append(dict(candidate=case, intact_outer_ionic_sigma_S_cm=sigma,
                             ideal_inner_electronic_current_upper_A_cm2=reference["electronic_ideal_inner_upper_A_cm2"],
                             **result))
        if design == "binary_columns":
            for grid in (8, 16, 24):
                asr = contact_asr(read_mask(spec[design], grid), inner_cm, outer_cm,
                                  inner_phase_sigma, 1e-6, other_contact)
                grid_check.append(dict(inner_grid=grid, outer_ionic_sigma_S_cm=1e-6, **find_limit(asr, budget)))
    report = dict(
        scope="Conditional co-design for an intact outer layer with explicit current spreading. A common "
              "local resistance per beta contact area applies at the model metal-side beta contact and the "
              "beta/outer interface. The 2 ohm cm2 film-area term is assigned to other contacts in this scenario. "
              "Electronic conductivity of the outer layer is independently held at the previous assumed value.",
        source_hashes={p.relative_to(ROOT).as_posix(): sha(p) for p in (JOINT, source, geometry, TEXTURE)},
        outer_electronic_sigma_S_cm=prior["assumed_outer_matrix_electronic_sigma_S_cm"],
        leakage_budget_A_cm2=prior["leakage_budget_A_cm2"], film_ASR_budget_ohm_cm2=budget,
        rows=rows, binary_fixed_geometry_grid_sensitivity=grid_check,
        measured_interface_ASR=None, qualified_candidates=[],
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for sigma in OUTER_SIGMA:
        limits = [r["max_local_ASR_each_contact_ohm_cm2"] for r in rows
                  if r["intact_outer_ionic_sigma_S_cm"] == sigma]
        print(sigma, limits)
    print("Binary grid sensitivity:", grid_check)


if __name__ == "__main__":
    main()
