"""Join the retro target's solid inventory to the registered forward voxel results."""

import json

import numpy as np

from audit_joint_SEI_voxel_evidence import EXPANDED, ROOT, face_spans, sha
from screen_partial_SEI_channel_blockage import OUT as BLOCKAGE

RETRO = ROOT.parent / "sei_retro_synthesis_review"
OUT = ROOT / "results/retro_target_geometry_evidence.json"


def geometry_result(mask, phases, volumes, target, engineering):
    inner = target["inner"]
    labels, counts = np.unique(mask, return_counts=True)
    fractions = dict.fromkeys(volumes, 0.)
    for index, count in zip(labels, counts, strict=True):
        fractions[phases[int(index)]] = float(count/mask.size)
    for phase, rule in inner["phase_fraction"].items():
        if phase not in fractions:
            raise ValueError(f"Absent phase identity: {phase}")
    in_window = {phase: abs(fractions[phase] - row["nominal"]) <= row["absolute_tolerance"]
                 for phase, row in inner["phase_fraction"].items()}
    non_target = 1. - sum(fractions[phase] for phase in in_window)
    oxide_ok = fractions["Li2O_antifluorite"] <= inner["byproduct_fraction_caps"]["Li2O"]
    budget_ok = all(in_window.values()) and oxide_ok and non_target <= inner["total_non_target_fraction_cap"]
    beta = mask == phases.index("Li3N_beta_ideal")
    through = face_spans(beta, axis=0)
    return dict(
        phase_fractions=fractions, through_thickness_beta=through,
        phase_nmole_cm2={key: fraction * inner["thickness_nm"]*100/volumes[key]
                          for key, fraction in fractions.items()},
        composition_pass=budget_ok, meets_stiffness_scenario=engineering["E_z_GPa"] >= engineering["E_min"],
        meets_ionic_scenario=engineering["ASR"] <= engineering["ASR_max"],
        E_z_GPa=engineering["E_z_GPa"], reference_film_ASR_ohm_cm2=engineering["ASR"],
    )


def main():
    files = dict(
        target=RETRO / "target_LiF_Li3N.proposed.yaml",
        volume=RETRO / "v2_volume_controls.json",
        engineering=ROOT / "config/sei_inverse_targets_v1.json",
        binary=ROOT / "results/joint_SEI_spatial_outer_screen_v1.json",
        blockage=BLOCKAGE / "comparison.json", elasticity=BLOCKAGE / "mechanical_transport_comparison.json",
        refinement=BLOCKAGE / "mechanical_transport_refinement.json",
        coupled=BLOCKAGE / "coupled_junction_budget_32.json", junction=BLOCKAGE / "junction_ASR_limits_32.json",
    )
    data = {key: json.loads(path.read_bytes()) for key, path in files.items()}
    target = data["target"]
    volumes = {key: row["molar_volume_cm3_mol"] for key, row in data["volume"]["phase_molar_volume_evidence"].items()}
    phases = ("LiF_rocksalt", "Li3N_beta_ideal", "Li2O_antifluorite")
    c = data["blockage"]["test_conditions"]
    assert c == data["binary"]["conditions"] == data["refinement"]["test_conditions"]
    assert c["inner_nm"] == target["inner"]["thickness_nm"]
    limits = dict(E_min=data["engineering"]["inner_min_GPa"], ASR_max=c["film_budget_ohm_cm2"])
    rows = []
    for row in data["binary"]["designs"]:
        path = EXPANDED / row["voxel_file"]
        assert sha(path) == row["voxel_sha256"]
        with np.load(path, allow_pickle=False) as source:
            mask = source["phase_index_zyx"]
        result = geometry_result(
            mask, phases, volumes, target, dict(limits, E_z_GPa=row["inner_E_z_GPa"],
                 ASR=row["explicit_outer"]["at_reference"]["film_ASR_ohm_cm2"]),
        )
        assert result["through_thickness_beta"] == row["beta_through_connectivity"]
        rows.append(dict(design=row["design_id"], family="binary", mesh_size=8, **result))
    bank = BLOCKAGE / data["blockage"]["voxel_and_flux_archive"]
    assert sha(bank) == data["blockage"]["archive_sha256"] == data["elasticity"]["mask_archive_sha256"]
    assert sha(files["elasticity"]) == data["refinement"]["coarse_report_sha256"]
    with np.load(bank, allow_pickle=False) as source:
        masks = source["phase_index_zyx"]
    for texture, series in data["elasticity"]["results"].items():
        fine = data["refinement"]["results"][texture]
        for row in series["per_mask"]:
            index = row["mask_id"]
            finest = fine.get(str(index))
            sample = finest["by_grid"]["32"] if finest else row
            result = geometry_result(
                masks[index], phases, volumes, target, dict(limits, E_z_GPa=sample["E_z_GPa"],
                      ASR=sample["film_ASR_ohm_cm2"]),
            )
            assert result["through_thickness_beta"] == (data["blockage"]["designs"][index]["intact_columns"] > 0)
            rows.append(dict(design=f"{texture}/{index}", family="Li2O_ternary",
                             mesh_size=32 if finest else 8, **result))
    flags = ("composition_pass", "through_thickness_beta", "meets_stiffness_scenario", "meets_ionic_scenario")
    summary = {}
    for family in ("binary", "Li2O_ternary"):
        selected = [row for row in rows if row["family"] == family]
        summary[family] = dict(cases=len(selected), stage_counts={
            flag: sum(all(row[key] for key in flags[:i+1]) for row in selected)
            for i, flag in enumerate(flags)
        })
    assert len(rows) == 533
    assert (data["coupled"]["source_geometry_sha256"] == sha(bank)
            and data["coupled"]["source_limits_sha256"] == sha(files["junction"])
            and data["junction"]["source_refinement_sha256"] == sha(files["refinement"]))
    screened, = [row for row in data["coupled"]["rows"]
                 if row["outer_sigma_S_cm"] == 1e-5 and row["each_external_local_ASR_ohm_cm2"] == 1.]
    comparison = [
        dict(design=row["design"], E_z_GPa=row["E_z_GPa"], passes_mechanical_threshold=row["meets_stiffness_scenario"],
             film_ASR_ohm_cm2=screened["film_ASR_with_ideal_internal_junction_ohm_cm2"])
        for row in rows if row["family"] == "Li2O_ternary" and row["design"].endswith("/0")
        and row["composition_pass"] and row["through_thickness_beta"] and row["mesh_size"] == 32
    ]
    assert len(comparison) == 2
    report = dict(
        scope="A fixed 80 nm dense inner geometry evaluated against the provisional retro target. Ionic and "
              "elastic results are scoped model scenarios. Exterior coverage, leakage, wet mechanics, fracture "
              "and kinetic feasibility are not proven by these registrations.",
        source_sha256={key: sha(path) for key, path in files.items()}, ternary_mask_sha256=sha(bank),
        tested_conditions=c, numerical_thresholds=limits,
        phase_label_order=phases, summary=summary, evaluated_designs=rows, qualified_candidates=[],
        unblocked_mask_alternative_outer_scenario=dict(conditions=screened, designs=comparison),
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
