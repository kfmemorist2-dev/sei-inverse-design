"""Compare elastic and ionic behavior on the same 256 fixed-composition masks."""

import json

import numpy as np

from homogenize_sei_voxels import homogenize
from screen_partial_SEI_channel_blockage import OUT as BANK, SOURCE, sha
from screen_ternary_local_stress import LOADS, OUT as LOCAL_STRESS, von_mises
from screen_ternary_oxide_location import ROOT, orientation_cases

OUT = ROOT / "results/ternary_partial_channel_blockage_v1/mechanical_transport_comparison.json"
TOLERANCE = 1e-8


def evaluate(mask, tensor, ionic):
    effective, stress = homogenize(mask, tensor,
                                   macroscopic_stress=LOADS["through_thickness_tension"])
    fractions = np.bincount(mask.ravel(), minlength=3) / mask.size
    voigt = np.einsum("i,ijk->jk", fractions, tensor)
    reuss = np.linalg.inv(np.einsum("i,ijk->jk", fractions, np.linalg.inv(tensor)))
    if min(np.linalg.eigvalsh(voigt - effective).min(),
           np.linalg.eigvalsh(effective - reuss).min()) < -TOLERANCE:
        raise ValueError("Computed stiffness falls outside the Voigt–Reuss bounds")
    return dict(
        E_z_GPa=float(1 / np.linalg.inv(effective)[2, 2]),
        beta_von_mises_p95_per_unit_stress=float(np.quantile(von_mises(stress)[mask.ravel() == 1], .95)),
        film_ASR_ohm_cm2=ionic["film_ASR_ohm_cm2"],
        Li_side_peak_flux_mA_cm2=ionic["Li_side_flux"]["peak_mA_cm2"],
        scenario_ASR_budget_pass=ionic["budget_pass"],
    )


def objective(row):
    return [-row["E_z_GPa"], row["film_ASR_ohm_cm2"],
            row["Li_side_peak_flux_mA_cm2"], row["beta_von_mises_p95_per_unit_stress"]]


def nondominated(rows):
    values = np.asarray([objective(row) for row in rows])
    keep = []
    for index, target in enumerate(values):
        delta = values - target
        dominated = np.any(np.all(delta <= TOLERANCE, axis=1) & np.any(delta < -TOLERANCE, axis=1))
        if not dominated:
            keep.append(rows[index]["mask_id"])
    return keep


def main():
    source_path = SOURCE / "comparison.json"
    source = json.loads(source_path.read_bytes())
    transport_path = BANK / "comparison.json"
    transport = json.loads(transport_path.read_bytes())
    mask_path = BANK / transport["voxel_and_flux_archive"]
    if sha(source_path) != transport["source_model_sha256"] or sha(mask_path) != transport["archive_sha256"]:
        raise ValueError("Mechanical and transport geometries must match the archived mask bank")
    with np.load(mask_path, allow_pickle=False) as archive:
        masks = archive["phase_index_zyx"]
    phases = source["phase_elastic_evidence"]
    ids = [phase["phase_id"] for phase in phases]
    if ids != ["COD:9008667", "project_polymorph:beta_Li3N_ideal", "COD:9009059"]:
        raise ValueError("Unexpected mask-to-tensor phase order")
    for phase in phases:
        if sha(ROOT / phase["source_audit_path"]) != phase["source_audit_sha256"]:
            raise ValueError(f"Elasticity audit changed for {phase['phase_id']}")
    base = np.array([phase["Cij_GPa"] for phase in phases])
    textures = {"LiF_001_beta_c_through": base,
                "LiF_111_beta_c_through": orientation_cases(base)["LiF_111_beta_c_through"]}
    assert masks.shape[0] == 256 and [row["mask_id"] for row in transport["designs"]] == list(range(256))
    expected = np.array([transport["phase_fractions"][key] for key in ("LiF", "beta_Li3N", "Li2O")])
    for mask in masks:
        assert np.array_equal(np.bincount(mask.ravel(), minlength=3) / mask.size, expected)

    local_path = LOCAL_STRESS / "local_stress.json"
    local = json.loads(local_path.read_bytes())
    if local["ternary_source_sha256"] != sha(source_path):
        raise ValueError("Reference stress calculation uses a different source")
    results = {}
    for texture, tensor in textures.items():
        rows = [dict(mask_id=index, blocked_columns=row["occluded_columns"],
                     **evaluate(masks[index], tensor, row["spatial"]))
                for index, row in enumerate(transport["designs"])]
        frontier = nondominated(rows)
        # Reuse independent finer-grid transport outputs for the three shared sentinels.
        refinement = {}
        for key, record in transport["fixed_geometry_16_voxel_refinements"].items():
            mask = masks[int(key)].repeat(2, axis=0).repeat(2, axis=1).repeat(2, axis=2)
            refinement[key] = evaluate(mask, tensor, record["spatial"])
        for key, name in (("0", "oxide_in_matrix_3"), ("255", "oxide_interrupts_columns_3")):
            reference, = [row for row in local["results"] if row["load"] == "through_thickness_tension"
                          and row["texture"] == texture and row["geometry"] == name]
            previous_p95 = reference["regions"]["beta_Li3N"]["von_mises_GPa"]["p95"]
            if not np.allclose([refinement[key]["E_z_GPa"], refinement[key]["beta_von_mises_p95_per_unit_stress"]],
                               [reference["E_xyz_GPa"][2], previous_p95], rtol=1e-9):
                raise ValueError("Refined end member differs from the archived stress result")
        results[texture] = dict(
            per_mask=rows, pareto_mask_ids_on_coarse_grid=frontier,
            refined_sentinels=refinement,
            modulus_range_GPa=[min(row["E_z_GPa"] for row in rows), max(row["E_z_GPa"] for row in rows)],
            scenario_ASR_budget_passes=sum(row["scenario_ASR_budget_pass"] for row in rows),
        )
    report = dict(
        scope="Perfectly bonded periodic linear elasticity and steady linear through-film ion transport; "
              "phase conductivity, outer-layer and electrical interface assumptions are inherited from the "
              "archived transport model. Stress statistics under uniaxial tension are diagnostic.",
        objective_order=["maximize E_z", "minimize film ASR", "minimize peak Li-side flux",
                         "minimize beta-phase p95 von Mises stress per unit load"],
        elastic_source_sha256=sha(source_path), transport_source_sha256=sha(transport_path),
        independent_stress_replay_source_sha256=sha(local_path),
        mask_archive_sha256=sha(mask_path), phase_fractions=transport["phase_fractions"],
        coarse_grid_zyx=list(masks.shape[1:]), refined_grid_zyx=[2 * n for n in masks.shape[1:]],
        results=results, fracture_toughness=None, qualified_candidates=[],
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for texture, result in results.items():
        print(texture, result["modulus_range_GPa"], len(result["pareto_mask_ids_on_coarse_grid"]),
              result["scenario_ASR_budget_passes"])


if __name__ == "__main__":
    main()
