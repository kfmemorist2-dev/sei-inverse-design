"""Invert the intact-film ASR budget for beta-Li3N conductivity."""

import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from network_solver import conductivity, solve_voltage


def solve_case(inner, cfg, conditions, outer_values=(1e-6, 2e-6), contact_values=(0., .05, .1, .15)):
    n = inner.shape[0]
    voxel = conditions["inner_nm"] * 1e-7 / n
    outer_z = round(conditions["outer_nm"] * 1e-7 / voxel)
    if not np.isclose(outer_z * voxel, conditions["outer_nm"] * 1e-7, rtol=1e-12, atol=0):
        raise ValueError("Outer thickness does not match the voxel size")
    shape = (outer_z, *inner.shape[1:])
    mask = np.concatenate((inner, np.full(shape, 3, dtype=inner.dtype)))
    lower = inner[0] == 1
    film_cm = (conditions["inner_nm"] + conditions["outer_nm"]) * 1e-7
    budget = conditions["film_budget_ohm_cm2"]
    beta_zyx = np.asarray(cfg.get("beta_sigma_zyx_relative_to_z", (1., 1., 1.)), dtype=float)
    if beta_zyx.shape != (3,) or not np.isfinite(beta_zyx).all() or beta_zyx[0] != 1 or np.min(beta_zyx) <= 0:
        raise ValueError("Expected three positive beta conductivities normalized to the film normal")
    results = []
    for outer in outer_values:
        for contact in contact_values:
            def asr(log_beta):
                sigma = np.asarray([[cfg["LiF_ionic_sigma_S_cm"]] * 3, beta_zyx * 10**log_beta,
                                    cfg["carbonate_sigma_zyx"], [outer] * 3])
                conductance = conductivity(
                    sigma[mask], 0, phase=mask, voxel_cm=voxel, linear_solver=solve_voltage,
                    terminal_asr=(contact * lower, 0.), interface_pairs_asr={(1, 3): contact},
                )
                return film_cm / conductance + conditions["assumed_sum_contact_ASR_ohm_cm2"]

            low, high = -8., -2.
            asr_low, asr_high = asr(low), asr(high)
            if not np.isfinite([asr_low, asr_high]).all() or not asr_low > asr_high:
                raise ValueError("The positive-conductivity bracket did not obey monotonicity")
            needed = None
            if asr_low > budget >= asr_high:
                root = brentq(lambda log: asr(log) - budget, low, high, xtol=1e-8)
                if not np.isclose(asr(root), budget, atol=2e-6, rtol=0):
                    raise ValueError("Threshold failed numerical verification")
                needed = 10**root
            baseline = asr(np.log10(cfg["beta_baseline_ionic_sigma_S_cm"]))
            results.append(dict(outer_sigma_S_cm=outer, local_ASR_each_beta_contact_ohm_cm2=contact,
                                beta_sigma_threshold_S_cm=needed, beta_sigma_bracket_S_cm=[10**low, 10**high],
                                film_ASR_at_bracket_ohm_cm2=[asr_low, asr_high],
                                film_ASR_at_beta_baseline_ohm_cm2=baseline,
                                meets_budget_at_beta_baseline=baseline <= budget))
    return results


def main():
    root = Path(__file__).resolve().parent
    cfg = json.loads((root / "manifest.json").read_bytes())
    array = int(os.environ["SLURM_ARRAY_TASK_ID"])
    job = int(os.environ["SLURM_JOB_ID"])
    if os.environ.get("CUDA_VISIBLE_DEVICES"):
        raise ValueError("This solve requires only CPU resources")
    for name, digest in cfg["files"].items():
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Input file changed: {name}")
    case = cfg["cases"][array]
    with np.load(root / case["mask"], allow_pickle=False) as data:
        labels = data["phase_index_zyx"]
    if labels.shape != (8, 8, 8) or not np.array_equal(
        np.bincount(labels.ravel(), minlength=3)/labels.size, case["phase_fractions"]
    ):
        raise ValueError("Voxel labels or composition changed")
    rows = []
    for grid in cfg.get("inner_grids", (16, 32)):
        if grid % 8:
            raise ValueError("Only physical-mask-preserving mesh refinements are supported")
        n = grid // 8
        inner = labels.repeat(n, 0).repeat(n, 1).repeat(n, 2)
        rows.extend(dict(inner_grid=grid, **r) for r in solve_case(
            inner, case, cfg["conditions"], cfg.get("outer_values", (1e-6, 2e-6)),
            cfg.get("contact_values", (0., .05, .1, .15)),
        ))
    output = dict(job=job, array_task=array, case=case["id"], rows=rows, properties_admitted=False,
                  frozen_manifest_sha256=hashlib.sha256((root / "manifest.json").read_bytes()).hexdigest())
    destination = Path(sys.argv[1])
    destination.mkdir(parents=True, exist_ok=True)
    with (destination / f"job{job}.json").open("x", encoding="utf-8") as file:
        json.dump(output, file, indent=2, allow_nan=False)
        file.write("\n")
    print(f"{case['id']}: {len(rows)} verified scenario treatments", flush=True)


if __name__ == "__main__":
    main()
