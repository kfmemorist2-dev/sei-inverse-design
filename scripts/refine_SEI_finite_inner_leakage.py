"""Check the electronic leakage crossing at two resolutions for one physical defect."""

import json

import numpy as np
from scipy.optimize import brentq

from compare_sei_3d import conductivity
from screen_SEI_ion_electron_requirements import OUT, sha
from screen_SEI_shared_outer_defects import BANK


def crossing(inner, outer, sigma, bias, length, budget, guess, contrast):
    inner_weight = np.where(inner == 1, contrast, 1.)
    outer_weight = np.where(outer, 1e6, 1.)

    def evaluate(log_ratio):
        field = np.concatenate((inner_weight * 10**log_ratio, outer_weight))
        return bias * sigma * conductivity(field, axis=0) / length

    middle = np.log10(guess/sigma)
    low, high = middle - .5, middle + .5
    assert evaluate(low) < budget < evaluate(high)
    root = brentq(lambda value: evaluate(value) - budget, low, high, xtol=1e-7)
    if not np.isclose(evaluate(root), budget, rtol=1e-6, atol=0):
        raise ValueError("Electronic budget solution did not replay")
    return float(sigma * 10**root)


def main():
    source = OUT / "finite_inner_leakage.json"
    previous = json.loads(source.read_bytes())
    joint = OUT / "shared_outer_defect_scenarios.json"
    assert sha(joint.read_bytes()) == previous["source_joint_sha256"]
    paired = json.loads(joint.read_bytes())
    e = json.loads((OUT / "requirements.json").read_bytes())
    t = json.loads((BANK / "comparison.json").read_bytes())
    path = OUT / e["outer_barrier_mask_archive"]
    bank = BANK / t["voxel_and_flux_archive"]
    assert sha(path.read_bytes()) == paired["geometry_archive_sha256"]
    assert sha(bank.read_bytes()) == t["archive_sha256"]
    with np.load(path, allow_pickle=False) as data:
        outer = data["conductive_residue"][3]
    with np.load(bank, allow_pickle=False) as data:
        inner = data["phase_index_zyx"][0].repeat(2, 0).repeat(2, 1).repeat(2, 2)
    assert outer.shape == (4, 16, 16) and inner.shape == (16, 16, 16)
    assert outer.sum() == 4 and np.count_nonzero(outer.all(axis=0)) == 1
    rows = []
    for row in previous["results"]:
        if row["mask_index"] != 3:
            continue
        initial = row["crossing_inner_matrix_sigma_S_cm"]
        inputs = (previous["assumed_outer_matrix_electronic_sigma_S_cm"], previous["bias_V"],
                  sum(e["matched_model_thickness_nm"])*1e-7, previous["electronic_budget_A_cm2"], initial,
                  row["nitride_to_inorganic_matrix_electronic_contrast"])
        coarse = crossing(inner, outer, *inputs)
        if not np.isclose(coarse, initial, rtol=1e-6, atol=0):
            raise ValueError("Coarse-grid result could not be replayed")
        fine = crossing(inner.repeat(2, 0).repeat(2, 1).repeat(2, 2),
                        outer.repeat(2, 0).repeat(2, 1).repeat(2, 2), *inputs)
        entry = dict(nitride_to_matrix_electron_contrast=inputs[-1], coarse_threshold_S_cm=coarse,
                     fine_threshold_S_cm=fine, relative_threshold_change=(fine/coarse-1))
        rows.append(entry)
        print(entry, flush=True)
    assert len(rows) == 2
    report = dict(
        scope="Fixed 5 nm square hole extending through the 20 nm outer film. Exact voxel subdivision, "
              "Ohmic transport with prescribed coefficients, and ideal electronic contacts.",
        source_sha256=sha(source.read_bytes()), hole_footprint_area_fraction=float(outer[0].mean()),
        defect_to_outer_electronic_contrast=1e6,
        inner_grid_sizes=[16, 32], rows=rows, experimental_electron_conductivity_verified=False,
    )
    (OUT / "finite_inner_leakage_refinement.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
