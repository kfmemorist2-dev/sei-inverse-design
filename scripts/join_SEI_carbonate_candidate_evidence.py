"""Join model evidence on identical LiF/beta-Li3N/Li2CO3 spatial masks."""

import hashlib
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
MECHANICAL = "results/sei_carbonate_texture_stress_20261125/job_200314.json"
MECHANICAL_CFG = "deployment/sei_carbonate_texture_stress_v1/manifest.json"
IONIC = "results/beta_charge_diffusion_requirements_v1.json"
IONIC_CFG = "deployment/beta_ionic_requirement_cpu_grid_v2/manifest.json"
ELECTRONIC = "results/ternary_carbonate_outer_electronic_leakage_v1/summary.json"
GEOMETRY = "results/ternary_LiF_beta_Li3N_Li2O_v1/comparison.json"
CONTACT = "results/ternary_carbonate_Li_contact_audit_v1.json"


def read(path):
    return json.loads((ROOT / path).read_bytes())


def sha(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def main():
    sources = (MECHANICAL, MECHANICAL_CFG, IONIC, IONIC_CFG, ELECTRONIC, GEOMETRY, CONTACT)
    mechanics, mcfg, ionic, icfg, electronic, geometry, contact = map(read, sources)
    hashes = {key: sha(key) for key in sources}
    assert mechanics["manifest_sha256"] == hashes[MECHANICAL_CFG]
    assert ionic["source_hashes"][IONIC_CFG] == hashes[IONIC_CFG]
    assert mcfg["sources"][GEOMETRY] == electronic["input_hashes"][GEOMETRY] == (
        contact["source_hashes"][GEOMETRY]) == hashes[GEOMETRY]
    geometry_rows = {row["id"]: row for row in geometry["designs"]}
    ionic_rows = {row["id"]: row for row in icfg["cases"]}
    contact_rows = {row["id"]: row for row in contact["results"]}
    rows = []
    for case in mcfg["cases"]:
        name = case["id"]
        texture = "binary_reference" if name == "binary_columns" else "fast_axis_through_film"
        key = f"{name}/{texture}"
        mesh, transport = geometry_rows[name], ionic_rows[key]
        mask = case["mask"]
        assert mcfg["files"][mask] == icfg["files"][transport["mask"]] == mesh["voxel_sha256"]
        assert case["fractions"] == transport["phase_fractions"] == mesh["phase_fractions"]
        assert mesh["beta_spans_thickness"]
        data = {(r["texture"], r["load"]): r for r in mechanics["rows"] if r["case"] == name}
        by_texture = {}
        for lif in ("LiF_001", "LiF_111"):
            t = data[lif, "through_thickness_tension"]
            s = data[lif, "through_thickness_x_shear"]
            assert abs(t["E_z_GPa"] - s["E_z_GPa"]) < 1e-8
            by_texture[lif] = dict(E_z_GPa=t["E_z_GPa"], principal_tension_p95_GPa=t["beta_principal_tension_p95_GPa"],
                                   shear_xz_abs_p95_GPa=s["beta_abs_xz_p95_GPa"])
        treatments = [r for r in ionic["treatments"] if r["candidate"] == key]
        assert len(treatments) == 4 and {r["local_ASR_each_beta_contact_ohm_cm2"] for r in treatments} == {.1}
        leak = [r for r in electronic["cases"] if r["candidate"] == key and r["beta_electronic_contrast"] == 100]
        assert len(leak) == 4
        leakage = {r["outer_scenario"]: max(r["predicted_current_A_cm2"]) for r in leak}
        assert len(leakage) == 4
        mask_path = ROOT / "deployment/sei_carbonate_texture_stress_v1" / mask
        assert sha(mask_path.relative_to(ROOT)) == mesh["voxel_sha256"]
        with np.load(mask_path, allow_pickle=False) as archive:
            labels = archive["phase_index_zyx"]
        face = [(np.bincount(labels[i].ravel(), minlength=3) / labels[i].size).tolist() for i in (0, -1)]
        chemistry = contact_rows.get(key) if case["fractions"][2] else None
        if chemistry:
            assert [r[1] for r in face] == chemistry["beta_face_exposure"]["face_area_fraction_bottom_top"]
            assert [r[2] for r in face] == chemistry["carbonate_face_exposure"]["face_area_fraction_bottom_top"]
            assert chemistry["Li2CO3_starting_fraction"] == case["fractions"][2]
        contact_evidence = dict(face_phase_fractions_bottom_top=face, selected_carbonate_conversion=chemistry,
                                LiF_Li_and_beta_Li_interface_stability_validated=False)
        rows.append(dict(candidate=key, phase_fractions=case["fractions"], mask_sha256=mesh["voxel_sha256"],
                         mechanics=by_texture, ionic_treatments=treatments, max_sampled_leakage_A_cm2=leakage,
                         Li_contact=contact_evidence))
    assert len(rows) == 4 and len({r["candidate"] for r in rows}) == 4
    spread = []
    for outer in (1e-6, 2e-6):
        def values(row):
            by_grid = {r["inner_grid"]: r["beta_sigma_threshold_S_cm"] for r in row["ionic_treatments"]
                       if r["outer_sigma_S_cm"] == outer}
            return by_grid[48], by_grid[64]
        pairs = [values(row) for row in rows]
        finest = [x[1] for x in pairs]
        delta = max(finest) - min(finest)
        refinement = min(abs(a - b) for a, b in pairs)
        spread.append(dict(outer_sigma_S_cm=outer, range_at_64_S_cm=[min(finest), max(finest)],
                           spread_S_cm=delta, smallest_48_to_64_change_S_cm=refinement,
                           composition_order_resolved_by_grid_check=delta > refinement))
    output = dict(
        source_sha256=hashes, phase_order=["LiF", "beta-Li3N", "Li2CO3"], candidates=rows,
        ionic_composition_comparison=spread, leakage_budget_A_cm2=electronic["leakage_budget_A_cm2"],
        leakage_bias_V=electronic["bias_V"],
        carbonate_Li_contact_scenario=dict(route=contact["selected_route"],
            energy_eV_per_balanced_reaction=contact["energy_eV_per_balanced_reaction_at_metallic_Li"],
            retained_carbon_model=contact["carbon_product_model"],
            provisional_Li2O_inner_volume_cap=contact["provisional_Li2O_cap_fraction_of_fixed_inner_volume"],
            direct_contact_and_kinetics_validated=contact["direct_contact_and_kinetics_validated"]),
        scope="Common geometry. Transport inputs were prescribed; mechanics uses perfect bonding and traction-controlled linear elasticity.",
        fully_qualified_candidates=[],
    )
    path = ROOT / "results/sei_carbonate_candidate_evidence_20261125.json"
    path.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(spread))


if __name__ == "__main__":
    main()
