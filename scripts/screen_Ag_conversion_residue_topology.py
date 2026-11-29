"""Apply contact-audited Ag inventories to matched 3D electronic leakage scenarios."""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import label

from compare_sei_3d import conductivity
from screen_ternary_oxide_location import spans_thickness

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
REACTIONS = RESULTS / "Li_contact_product_volume_v1.json"
GEOMETRY = RESULTS / "ternary_LiF_beta_Li3N_Li2O_v1"
DUAL = RESULTS / "joint_SEI_ion_electron_requirements_v1/requirements.json"
OUT = RESULTS / "Ag_contact_product_topology_v1"
CONTRAST = (1e2, 1e4, 1e6)
LABELS = ("LiF", "beta_Li3N", "Li2S", "outer_dielectric", "Ag")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def metal_spans(mask):
    components, _ = label(mask)
    return bool(np.any(np.intersect1d(components[0], components[-1]) > 0))


def phase_cases(inner, ag_voxels, sulfide_voxels):
    n = inner.shape[0]
    assert inner.shape == (16, 16, 16)
    tissue = np.concatenate((inner, np.full((4, n, n), 3, dtype=np.uint8)))
    z, y, x = np.indices(tissue.shape)
    path = (y == 0) & (x == 2)
    assert np.all(tissue[:n][path[:n]] == 0)
    stable_matrix = (tissue == 0) & ~path
    rng = np.random.default_rng(26)
    sites = rng.permutation(np.flatnonzero(stable_matrix))
    tissue.ravel()[sites[:sulfide_voxels]] = 2
    dispersed = (tissue == 0) & ~path & (z > 0) & (z < n - 1)
    dispersed &= (z % 2 == 0) & (y % 2 == 1) & (x % 2 == 1)
    available = rng.permutation(np.flatnonzero(dispersed))
    assert len(available) >= ag_voxels and ag_voxels > len(tissue)
    for name, core in (
        ("dispersed_in_inner", np.zeros_like(tissue, dtype=bool)),
        ("inner_filament_outer_intact", path & (z < n)),
        ("outer_filament_with_one_gap", path & (z != n + 2)),
        ("full_film_filament", path),
    ):
        metal = core.copy()
        metal.ravel()[available[:ag_voxels - core.sum()]] = True
        model = np.where(metal, 4, tissue).astype(np.uint8)
        assert np.count_nonzero(model == 4) == ag_voxels
        assert np.count_nonzero(model == 2) == sulfide_voxels
        assert np.array_equal(model[:n] == 1, inner == 1) and spans_thickness(model[:n])
        assert metal_spans(metal) == (name == "full_film_filament")
        yield name, model


def conductive_scenarios(models, film_ceiling, outer_ceiling):
    results = {}
    for name, geometry in models:
        rows = []
        spanning = metal_spans(geometry == 4)
        omega = 1 / (geometry.shape[1] * geometry.shape[2])
        for contrast in CONTRAST:
            # Relative electronic properties only. Li2S is tied to the base
            # conductivity solely as a controlled sensitivity assumption.
            field = np.array([1., 10., 1., .1, contrast])[geometry]
            factor = conductivity(field, 0)
            assert 1 / np.mean(1 / field) * (1 - 1e-7) <= factor <= field.mean() * (1 + 1e-7)
            if name in ("dispersed_in_inner", "inner_filament_outer_intact"):
                assert factor <= 5 * .1 * (1 + 1e-7)
            if spanning:
                assert factor >= omega * contrast * (1 - 1e-7)
            rows.append(dict(
                assumed_Ag_to_LiF_electronic_sigma_ratio=contrast,
                effective_film_to_LiF_electronic_sigma_ratio=factor,
                scenario_LiF_sigma_ceiling_S_cm=film_ceiling/factor,
            ))
        results[name] = dict(
            metal_spans_full_film=spanning, Ag_inner_volume_fraction=float((geometry[:16] == 4).mean()),
            metal_voxels_in_outer=int(np.count_nonzero(geometry[16:] == 4)), contrasts=rows,
            band_structure_or_measured_sigma_admitted=False,
            full_filament_necessary_Ag_sigma_ceiling_S_cm=film_ceiling/omega if spanning else None,
            intact_outer_sufficient_sigma_ceiling_S_cm=outer_ceiling if name in (
                "dispersed_in_inner", "inner_filament_outer_intact"
            ) else None,
        )
    reference = results["dispersed_in_inner"]["contrasts"]
    for row in results.values():
        for scenario, baseline in zip(row["contrasts"], reference, strict=True):
            scenario["relative_to_same_inventory_dispersed_Ag"] = (
                scenario["effective_film_to_LiF_electronic_sigma_ratio"]
                / baseline["effective_film_to_LiF_electronic_sigma_ratio"]
            )
    return results


def main():
    reactions = json.loads(REACTIONS.read_bytes())
    dual = json.loads(DUAL.read_bytes())
    fixed_nm = reactions["fixed_inner_layer_nm"]
    assert fixed_nm == dual["matched_model_thickness_nm"][0] == 80
    assert dual["matched_model_thickness_nm"][1] == 20
    g = json.loads((GEOMETRY/"comparison.json").read_bytes())
    binary = next(row for row in g["designs"] if row["id"] == "binary_columns")
    seed = GEOMETRY / binary["voxel_file"]
    assert sha(seed) == binary["voxel_sha256"]
    with np.load(seed, allow_pickle=False) as file:
        mask = file["phase_index_zyx"]
    for axis in range(3):
        mask = np.repeat(mask, 2, axis=axis)
    assert mask.mean() == .125 and spans_thickness(mask)
    cases = {}
    bank = {}
    for witness in reactions["reactions"]:
        inventory = witness["product_inventory_for_5volpct_parent_fixed_80nm"]
        if "Ag" not in inventory:
            continue
        phase, = set(witness["reaction"]["reactants"]) - {"Li"}
        phi_ag = inventory["Ag"]["fraction_of_fixed_target_inner_volume"]
        phi_sulfide = inventory.get("Li2S", {}).get("fraction_of_fixed_target_inner_volume", 0.)
        ag_count, sulfide_count = [round(phi * mask.size) for phi in (phi_ag, phi_sulfide)]
        assert ag_count > 0 and abs(ag_count / mask.size - phi_ag) <= .5 / mask.size
        models = list(phase_cases(mask, ag_count, sulfide_count))
        for name, model in models:
            bank[f"{phase}_{name}"] = model
        cases[phase] = dict(
            reaction_calculation=witness["calculation_id"], source_audit=witness["source_audit"],
            source_audit_sha256=witness["source_audit_sha256"], volume_source_trial_parent_fraction=reactions["trial_parent_fraction"],
            original_target_inner_Ag_fraction=phi_ag, represented_Ag_total_inventory_voxels=ag_count,
            original_target_inner_Li2S_fraction=phi_sulfide, represented_Li2S_voxels=sulfide_count,
            model_scenarios=conductive_scenarios(models,
                dual["necessary_whole_film_effective_electronic_sigma_ceiling_S_cm"],
                dual["sufficient_electronic_sigma_ceiling_for_intact_outer_S_cm"]),
        )
    assert set(cases) == {"AgF", "Ag2S"}
    OUT.mkdir(exist_ok=True)
    voxels = OUT/"voxel_models_zyx.npz"
    np.savez_compressed(voxels, **bank)
    report = dict(
        fixed_film_nm=dual["matched_model_thickness_nm"], label_order=LABELS,
        input_file_hashes={path.relative_to(ROOT).as_posix():sha(path) for path in (REACTIONS, DUAL, seed)},
        assumed_electronic_bias_V=dual["assumed_electronic_test_bias_V"],
        assumed_max_electronic_current_A_cm2=dual["assumed_max_electronic_current_A_cm2"],
        other_phase_sigma_ratios_vs_LiF={"beta_Li3N":10, "Li2S":1, "outer_dielectric":.1},
        scope="Same retained Ag inventory for each product-topology comparison. In outer-penetration cases, "
              "Ag is redistributed from the inner to outer layer at fixed total inventory. Ionic beta geometry "
              "is held fixed, but no ionic conductivity for the new compositions is calculated. Metal and "
              "dielectric conductivity ratios are hypothetical; conversion and metal topology remain unmeasured.",
        product_cases=cases, voxel_file=voxels.name, voxel_file_sha256=sha(voxels),
        verified_absolute_electronic_conductivity=None, qualified_candidate=None,
    )
    (OUT/"comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for phase, data in cases.items():
        rows = data["model_scenarios"]
        print(phase, data["represented_Ag_total_inventory_voxels"],
              {name: row["contrasts"][-1]["relative_to_same_inventory_dispersed_Ag"] for name, row in rows.items()})


if __name__ == "__main__":
    main()
