"""Propagate audited carbonate numerical sensitivity onto fixed 3D geometry models."""

import argparse
import json

import numpy as np
from scipy.linalg import eigvalsh

from homogenize_sei_voxels import homogenize
from screen_ternary_carbonate_texture import MASK_DIR, OUT as TEXTURE_RESULT, ROOT, load_textures, rotate_stiffness, sha

PRECISION = ROOT / "results/carbonate_cut_precision_raw_20261120/precision_comparison.json"
OUT = PRECISION.parent / "composite_cutoff_sensitivity.json"


def main(variant="cut1150"):
    control, = [row for row in json.loads(PRECISION.read_bytes())["controls"] if row["variant"] == variant]
    fit = control["full_tensor_comparison"]["control_fit"]
    if control["closed_indices"] != list(range(24)) or not fit["accepted"]:
        raise ValueError(f"Expected 24 audited points and an accepted tensor for {variant}")
    output = OUT if variant == "cut1150" else PRECISION.parent / "composite_kfine_sensitivity.json"
    result_key = "cutoff1150_E_z_GPa" if variant == "cut1150" else "kfine_E_z_GPa"
    after_raw = np.array(fit["C_raw_GPa"])
    after = (after_raw + after_raw.T)/2
    textures, binding = load_textures()
    if binding["source_audit_sha256"] != control["baseline_audit_sha256"]:
        raise ValueError("The phase tensor uses a different baseline geometry")
    geometry_path = MASK_DIR / "comparison.json"
    source = json.loads(geometry_path.read_bytes())
    previous = json.loads(TEXTURE_RESULT.read_bytes())
    assert previous["source_geometry_table_sha256"] == sha(geometry_path)
    phases = source["phase_elastic_evidence"][:2]
    for phase in phases:
        assert sha(ROOT / phase["source_audit_path"]) == phase["source_audit_sha256"]
    background = [phase["Cij_GPa"] for phase in phases]
    grids = (8, 16)
    comparisons = []
    for row in previous["results"]:
        case, texture = row["placement_mask"], row["texture"]
        entry, = [d for d in source["designs"] if d["id"] == case]
        path = MASK_DIR / entry["voxel_file"]
        assert sha(path) == row["mask_sha256"] == entry["voxel_sha256"]
        with np.load(path, allow_pickle=False) as archive:
            mask = archive["phase_index_zyx"]
        before = textures[texture][1]
        frame = np.array(binding["texture_frames_in_elastic_coordinates"][texture])
        after_rotated = rotate_stiffness(after, frame)
        lower, *_, upper = eigvalsh(after_rotated, before)
        lower, upper = min(lower, 1.), max(upper, 1.)
        values = {}
        for grid in grids:
            repeat = grid//mask.shape[0]
            labels = mask.repeat(repeat, 0).repeat(repeat, 1).repeat(repeat, 2)
            old = homogenize(labels, np.array([*background, before]))
            new = homogenize(labels, np.array([*background, after_rotated]))
            if eigvalsh(new-lower*old)[0] < -1e-7 or eigvalsh(upper*old-new)[0] < -1e-7:
                raise ValueError("Composite violates constituent variational bounds")
            old_e, new_e = (float(1/np.linalg.inv(c)[2, 2]) for c in (old, new))
            if grid == 8 and not np.isclose(old_e, row["E_z_GPa"], rtol=1e-9):
                raise ValueError("Original geometry result did not replay")
            values[grid] = dict(baseline_E_z_GPa=old_e, difference_GPa=new_e-old_e,
                                relative_change=new_e/old_e-1, **{result_key: new_e})
        comparisons.append(dict(geometry=case, texture=texture, constituent_ratio_bound=[lower, upper],
                                voxel_sha256=sha(path), grids=values,
                                sampled_ionic_ASR_ohm_cm2=row["scenario_film_ASR_ohm_cm2"]))
    expected = {(entry["id"], texture) for entry in source["designs"] if entry["id"] != "binary_columns"
                for texture in textures}
    assert len(comparisons) == len(expected) and {(row["geometry"], row["texture"]) for row in comparisons} == expected
    checks = {}
    for grid in grids:
        original_order = sorted(comparisons, key=lambda row: row["grids"][grid]["baseline_E_z_GPa"], reverse=True)
        updated_order = sorted(comparisons, key=lambda row: row["grids"][grid][result_key], reverse=True)
        checks[grid] = dict(
            same_E_z_order=original_order == updated_order,
            max_abs_E_z_change_GPa=max(abs(r["grids"][grid]["difference_GPa"]) for r in comparisons),
        )
    scope = ("1050 to 1150 eV at fixed k mesh" if variant == "cut1150"
             else f"finer k grid {control['kmesh']} at fixed 1050 eV")
    report = dict(
        scope=f"Carbonate elastic tensor changes under {scope}. Perfect bonding and fixed voxel geometries. "
              "Variational bounds compare model elastic stiffnesses for this constituent change.",
        variant=variant, grid_summary=checks,
        control_tensor_manifest_sha256=control["manifest_sha256"],
        source_precision_sha256=sha(PRECISION), source_texture_sha256=sha(TEXTURE_RESULT),
        source_geometry_sha256=sha(geometry_path), comparisons=comparisons, qualified_candidates=[],
    )
    output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(checks))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variant", choices=("cut1150", "kfine"), default="cut1150")
    main(parser.parse_args().variant)
