"""Compute ionic response on the same Ag conversion geometries as leakage."""

import json

import numpy as np

from compare_sei_3d import conductivity
from screen_Ag_conversion_residue_topology import OUT, ROOT, sha
from screen_partial_SEI_channel_blockage import OUT as ION_BANK


def main():
    source = OUT / "comparison.json"
    geometry_report = json.loads(source.read_bytes())
    archive = OUT / geometry_report["voxel_file"]
    volume_path = "results/Li_contact_product_volume_v1.json"
    for path, digest in geometry_report["input_file_hashes"].items():
        if path != volume_path and sha(ROOT / path) != digest:
            raise ValueError(f"Ag scenario input changed: {path}")
    if sha(archive) != geometry_report["voxel_file_sha256"]:
        raise ValueError("Ag voxel archive is inconsistent")
    case_source = ROOT / "results/core_SEI_database_coverage.json"
    reviewed = json.loads(case_source.read_bytes())
    volume = json.loads((ROOT / volume_path).read_bytes())
    transport = ION_BANK / "comparison.json"
    inputs = json.loads(transport.read_bytes())
    config = inputs["test_conditions"]
    ref = inputs["scenario_ionic_conductivity_S_cm"]
    assert geometry_report["label_order"] == ["LiF", "beta_Li3N", "Li2S", "outer_dielectric", "Ag"]
    length_nm = sum(geometry_report["fixed_film_nm"])
    terminal = config["assumed_sum_contact_ASR_ohm_cm2"]/2
    electronic_LiF_sigma = 1e-10
    rows = []
    with np.load(archive, allow_pickle=False) as masks:
        for phase, record in geometry_report["product_cases"].items():
            witness, = [row for row in reviewed["phases"][phase]["observations"]["Li_contact_witness"]
                        if row["calculation_id"] == record["reaction_calculation"]]
            if (witness["value"] >= 0 or reviewed["source_audit_hashes"][witness["source_audit"]]
                    != record["source_audit_sha256"]):
                raise ValueError(f"Could not reproduce the {phase} reaction evidence")
            inventory, = [row for row in volume["reactions"] if row["calculation_id"] == witness["calculation_id"]]
            products = inventory["product_inventory_for_5volpct_parent_fixed_80nm"]
            if (inventory["source_audit_sha256"] != record["source_audit_sha256"]
                    or volume["trial_parent_fraction"] != record["volume_source_trial_parent_fraction"]
                    or products["Ag"]["fraction_of_fixed_target_inner_volume"] != record["original_target_inner_Ag_fraction"]
                    or products.get("Li2S", {}).get("fraction_of_fixed_target_inner_volume", 0.)
                    != record["original_target_inner_Li2S_fraction"]):
                raise ValueError(f"The current {phase} product volume differs from the geometric input")
            for model, e in record["model_scenarios"].items():
                labels = masks[f"{phase}_{model}"]
                assert labels.shape == (20, 16, 16)
                assert np.count_nonzero(labels == 4) == record["represented_Ag_total_inventory_voxels"]
                assert np.count_nonzero(labels == 2) == record["represented_Li2S_voxels"]
                for sulfide in (1e-9, 1e-6, 1e-4):
                    for outer in (1e-6, 1e-5):
                        coefficients = np.array([ref["LiF"], ref["beta_Li3N"], sulfide, outer, 1e-12])
                        sigma = conductivity(coefficients[labels], 0, voxel_cm=5e-7, terminal_asr=(terminal, terminal))
                        ion_asr = length_nm * 1e-7 / sigma
                        for context in e["contrasts"]:
                            leakage = (context["effective_film_to_LiF_electronic_sigma_ratio"] *
                                       electronic_LiF_sigma * geometry_report["assumed_electronic_bias_V"] /
                                       (length_nm * 1e-7))
                            rows.append(dict(
                                precursor=phase, model=model, Li2S_ionic_sigma_S_cm=sulfide, outer_ionic_sigma_S_cm=outer,
                                Ag_to_LiF_electron_sigma_contrast=context["assumed_Ag_to_LiF_electronic_sigma_ratio"],
                                ionic_ASR_ohm_cm2=ion_asr, electronic_current_A_cm2=leakage,
                                through_film_metal=e["metal_spans_full_film"],
                                both_transport_budgets_met=(ion_asr <= config["film_budget_ohm_cm2"]
                                    and leakage <= geometry_report["assumed_max_electronic_current_A_cm2"]),
                            ))
    assert len(rows) == 144
    for model in geometry_report["product_cases"]["AgF"]["model_scenarios"]:
        selected = [row["ionic_ASR_ohm_cm2"] for row in rows if row["precursor"] == "AgF"
                    and row["model"] == model and row["outer_ionic_sigma_S_cm"] == 1e-5]
        assert max(selected) == min(selected)
    data = dict(
        scope="Fixed 5 vol% precursor conversion inventory scenarios with fixed beta channels. "
              "Ohmic electron and ion properties are prescribed independently. Conversion, percolation, ionic "
              "kinetics and leakage are conditional on these selected geometries and coefficients.",
        electronic_source_sha256=sha(source), voxel_sha256=sha(archive), ionic_assumptions_sha256=sha(transport),
        reaction_coverage_sha256=sha(case_source), assumed_Ag_ionic_sigma_S_cm=1e-12,
        historical_volume_report_sha256=geometry_report["input_file_hashes"][volume_path],
        current_volume_report_sha256=sha(ROOT / volume_path),
        relevant_product_inventory_matches=True,
        assumed_LiF_electronic_sigma_S_cm=electronic_LiF_sigma,
        ionic_budget_ohm_cm2=config["film_budget_ohm_cm2"],
        electronic_budget_A_cm2=geometry_report["assumed_max_electronic_current_A_cm2"],
        rows=rows, qualified_candidates=[],
    )
    (OUT / "joint_transport.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(len(rows), sum(row["both_transport_budgets_met"] for row in rows))


if __name__ == "__main__":
    main()
