"""Locate the limiting ionic contact and quantify thickness/selectivity tradeoffs."""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import spsolve

from compare_sei_3d import conductivity

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
BLOCKAGE = RESULTS / "ternary_partial_channel_blockage_v1"
DUAL = RESULTS / "joint_SEI_ion_electron_requirements_v1/requirements.json"
OUT = RESULTS / "SEI_outer_thickness_contact_v1.json"
PARTITIONS = {
    "ideal_contacts": (0., 0., 0.),
    "Li_side_only": (2., 0., 0.),
    "inner_outer_only": (0., 2., 0.),
    "electrolyte_side_only": (0., 0., 2.),
    "split_external_terminals": (1., 0., 1.),
}
THICKNESSES = (5, 10, 20, 40)
SIGMA_BOUNDS = (4e-7, 1e-3)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def evaluate(inner, outer_nm, sigmas, outer_sigma, contacts, inner_nm, *, linear_solver=spsolve):
    spacing_cm = inner_nm * 1e-7 / inner.shape[0]
    count = round(outer_nm * 1e-7 / spacing_cm)
    assert np.isclose(count * spacing_cm, outer_nm * 1e-7)
    outer = np.full((count, *inner.shape[1:]), 3, dtype=inner.dtype)
    model = np.concatenate((inner, outer))
    li, junction, electrolyte = contacts
    pairs = {(phase, 3): junction for phase in range(3)} if junction else None
    effective = conductivity(np.r_[sigmas, outer_sigma][model], axis=0, voxel_cm=spacing_cm,
                             terminal_asr=(li, electrolyte), phase=model, interface_pairs_asr=pairs,
                             linear_solver=linear_solver)
    return (inner_nm + outer_nm) * 1e-7 / effective


def threshold(inner, outer_nm, sigmas, contacts, inner_nm, budget):
    lo, hi = np.log10(SIGMA_BOUNDS)

    def asr(log_sigma):
        return evaluate(inner, outer_nm, sigmas, 10**log_sigma, contacts, inner_nm)

    at_reference, at_upper = asr(lo), asr(hi)
    assert at_reference >= at_upper
    if at_reference <= budget:
        criterion = "met_at_lower_test_bound"
        required = SIGMA_BOUNDS[0]
    elif at_upper > budget:
        criterion = "unmet_within_test_range"
        required = None
    else:
        criterion = "resolved_threshold"
        root = brentq(lambda log_sigma: asr(log_sigma) - budget, lo, hi, xtol=1e-7)
        required = 10**root
        assert abs(asr(root) - budget) < 1e-5
    return dict(reference_outer_ASR_ohm_cm2=at_reference, upper_outer_ASR_ohm_cm2=at_upper,
                threshold_status=criterion, outer_ionic_sigma_threshold_S_cm=required)


def main():
    blockage_file = BLOCKAGE / "comparison.json"
    blockage = json.loads(blockage_file.read_bytes())
    dual = json.loads(DUAL.read_bytes())
    source_key = blockage_file.relative_to(ROOT).as_posix()
    assert dual["upstream_hashes"][source_key] == sha(blockage_file)
    bank = BLOCKAGE / blockage["voxel_and_flux_archive"]
    assert sha(bank) == blockage["archive_sha256"]
    designs = blockage["designs"]
    ids = {
        k: max((row for row in designs if row["intact_columns"] == k),
               key=lambda row: row["spatial"]["film_ASR_ohm_cm2"])["mask_id"]
        for k in (8, 4, 1)
    }
    settings = blockage["test_conditions"]
    budget = settings["film_budget_ohm_cm2"]
    inner_nm = settings["inner_nm"]
    indexed_ionic = blockage["scenario_ionic_conductivity_S_cm"]
    sigmas = np.array([indexed_ionic[k] for k in ("LiF", "beta_Li3N", "Li2O")])
    uniform = np.ones((16, 4, 4), dtype=np.uint8)
    for contacts in PARTITIONS.values():
        analytic = inner_nm * 1e-7 / sigmas[1] + 20e-7 / SIGMA_BOUNDS[0] + sum(contacts)
        numeric = evaluate(uniform, 20, sigmas, SIGMA_BOUNDS[0], contacts, inner_nm)
        assert np.isclose(numeric, analytic, rtol=1e-9, atol=0)
    allowable_leakage = dual["assumed_max_electronic_current_A_cm2"]
    bias = dual["assumed_electronic_test_bias_V"]
    entries = []
    with np.load(bank, allow_pickle=False) as data:
        for intact, index in ids.items():
            inner = data["phase_index_zyx"][index]
            for axis in range(3):
                inner = np.repeat(inner, 2, axis=axis)
            assert inner.shape == (16, 16, 16)
            for thickness in THICKNESSES:
                electron_ceiling = allowable_leakage * thickness * 1e-7 / bias
                for name, contacts in PARTITIONS.items():
                    result = threshold(inner, thickness, sigmas, contacts, inner_nm, budget)
                    floor = result["outer_ionic_sigma_threshold_S_cm"]
                    entries.append(dict(
                        intact_columns=intact, mask_id=index, outer_nm=thickness, contact_case=name,
                        sufficient_continuous_outer_electronic_sigma_ceiling_S_cm=electron_ceiling,
                        ratio_implied_by_separate_bounds=floor / electron_ceiling if floor else None,
                        **result,
                    ))
    previous = next(row for row in dual["joint_requirements_for_intact_outer"]
                    if row["intact_columns"] == 8 and row["sum_imposed_terminal_ASR_ohm_cm2"] == 2)
    baseline = next(row for row in entries if row["intact_columns"] == 8 and row["outer_nm"] == 20
                    and row["contact_case"] == "split_external_terminals")
    assert np.isclose(baseline["outer_ionic_sigma_threshold_S_cm"],
                      previous["modeled_outer_ionic_sigma_at_ASR_budget_S_cm"], rtol=1e-5, atol=0)
    assert len(entries) == len(ids) * len(THICKNESSES) * len(PARTITIONS)
    result = dict(
        input_summary_sha256={source_key: sha(blockage_file), DUAL.relative_to(ROOT).as_posix(): sha(DUAL)},
        source_voxel_bank_sha256=sha(bank), inner_nm=inner_nm, ASR_budget_ohm_cm2=budget,
        outer_sigma_test_bounds_S_cm=SIGMA_BOUNDS, phases=blockage["phase_fractions"],
        mask_selection="Worst reference-ASR placement from the original sampled grid within each tested intact-count group.",
        contact_order=["Li-side terminal", "inner/outer internal junction", "electrolyte-side terminal"],
        local_contact_ASR_ohm_cm2=PARTITIONS,
        verification="All contact partitions reproduce the analytical series ASR for uniform layers.",
        scope="Sensitivity of finite-volume ionic transport to explicit local contact placement. "
              "Electron ceiling applies to a continuous Ohmic outer barrier at the assumed test bias. "
              "The two conductivity bounds must be measured separately; their ratio alone cannot qualify a material.",
        results=entries, measured_outer_material=None, newly_qualified_candidate=None,
    )
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"{len(entries)} thickness/placement cases; "
          f"{sum(row['outer_ionic_sigma_threshold_S_cm'] is not None for row in entries)} meet the ionic budget in the scan")


if __name__ == "__main__":
    main()
