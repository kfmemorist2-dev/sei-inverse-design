"""Solve ionic transport on the same outer defects used for leakage bounds."""

import json

import numpy as np

from compare_sei_3d import conductivity
from screen_SEI_ion_electron_requirements import OUT as ELECTRON, sha
from screen_partial_SEI_channel_blockage import OUT as BANK, solve

OUT = ELECTRON / "shared_outer_defect_scenarios.json"


def main():
    efile = ELECTRON / "requirements.json"
    tfile = BANK / "comparison.json"
    electronic = json.loads(efile.read_bytes())
    transport = json.loads(tfile.read_bytes())
    defects = ELECTRON / electronic["outer_barrier_mask_archive"]
    inner_bank = BANK / transport["voxel_and_flux_archive"]
    if (sha(defects.read_bytes()) != electronic["outer_barrier_mask_archive_sha256"]
            or sha(inner_bank.read_bytes()) != transport["archive_sha256"]
            or sha(tfile.read_bytes()) != electronic["upstream_hashes"]["results/ternary_partial_channel_blockage_v1/comparison.json"]):
        raise ValueError("Mismatch in the model or geometry evidence")
    with np.load(inner_bank, allow_pickle=False) as archive:
        inner = archive["phase_index_zyx"][0].repeat(2, 0).repeat(2, 1).repeat(2, 2)
    with np.load(defects, allow_pickle=False) as archive:
        masks = archive["conductive_residue"]
        spacing_nm = float(archive["voxel_length_nm"])
    c = transport["test_conditions"]
    if inner.shape[0]*spacing_nm != c["inner_nm"] or masks.shape[1]*spacing_nm != c["outer_nm"]:
        raise ValueError("Ionic and electronic film thicknesses must match")
    sigmas = np.array([transport["scenario_ionic_conductivity_S_cm"][phase]
                      for phase in ("LiF", "beta_Li3N", "Li2O")])
    contacts = c["assumed_sum_contact_ASR_ohm_cm2"] / 2
    thickness_cm = (c["inner_nm"] + c["outer_nm"]) * 1e-7
    e_ceiling = electronic["sufficient_electronic_sigma_ceiling_for_intact_outer_S_cm"]
    current = electronic["assumed_max_electronic_current_A_cm2"]
    e_input = 0.01 * e_ceiling
    rows = []
    for outer in (1e-6, 1e-5):
        control = solve(inner, sigmas, dict(c, assumed_outer_sigma_S_cm=outer),
                        transport["current_mA_cm2"], explicit_outer=True)[0]["film_ASR_ohm_cm2"]
        for mask_index, defect in enumerate(masks):
            e_cases = [row for row in electronic["optional_penetration_sensitivity"] if row["mask_index"] == mask_index]
            for ion_ratio in ((0.01, 1., 100.) if defect.any() else (1.,)):
                field = np.concatenate((sigmas[inner], np.where(defect, ion_ratio * outer, outer)))
                sigma = conductivity(field, 0, voxel_cm=spacing_nm*1e-7, terminal_asr=(contacts, contacts))
                asr = thickness_cm / sigma
                if ion_ratio == 1. and not np.isclose(asr, control, rtol=1e-10):
                    raise ValueError("A neutral ionic contrast must reproduce the intact-layer result")
                if (ion_ratio - 1) * (asr - control) > 1e-8:
                    raise ValueError("The defect conductivity violated network monotonicity")
                for e in e_cases:
                    e_factor = e["outer_barrier_effective_to_matrix_electronic_sigma"]
                    upper = current * e_factor * e_input / e_ceiling
                    rows.append(dict(mask_index=mask_index, outer_ionic_sigma_S_cm=outer,
                                     ionic_defect_to_outer_contrast=ion_ratio,
                                     electronic_defect_to_outer_contrast=e["bypass_to_outer_sigma_contrast"],
                                     penetration_depth_nm=e["penetrated_outer_voxel_layers"] * spacing_nm,
                                     footprint_area_fraction=e["footprint_area_fraction"],
                                     ionic_film_ASR_ohm_cm2=asr,
                                     electronic_upper_current_A_cm2=upper,
                                     satisfies_both_scenario_budgets=bool(asr <= c["film_budget_ohm_cm2"] and upper <= current)))
    if len(rows) != 110:
        raise ValueError("Incomplete paired defect scenarios")
    report = dict(scope="Shared outer mask geometries. Ionic solver includes the inner domain and external terminal "
                        "ASR. Electronic bound assumes an equipotential inner domain. Both phase-conductivity "
                        "contrasts are independently prescribed, with no identification of the residue chemistry.",
                  source_electronic_sha256=sha(efile.read_bytes()), source_transport_sha256=sha(tfile.read_bytes()),
                  geometry_archive_sha256=sha(defects.read_bytes()), assumed_outer_electronic_sigma_S_cm=e_input,
                  electronic_budget_A_cm2=current, ionic_budget_ohm_cm2=c["film_budget_ohm_cm2"],
                  rows=rows, qualified_candidates=[])
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(len(rows), sum(row["satisfies_both_scenario_budgets"] for row in rows))


if __name__ == "__main__":
    main()
