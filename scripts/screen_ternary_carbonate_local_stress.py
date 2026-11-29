"""Calculate stress localization in LiF/β-Li3N/Li2CO3 voxel geometries."""

import json

import numpy as np

from evaluate_sei_bridge_mechanics import von_mises
from homogenize_sei_voxels import homogenize
from screen_ternary_carbonate_texture import MASK_DIR, OUT as TEXTURE_RESULT, ROOT, load_textures, rotate_stiffness, sha
from screen_ternary_local_stress import LOADS, next_to, statistics


PRECISION = ROOT / "results/carbonate_cut_precision_raw_20261120/precision_comparison.json"
SENSITIVITY = PRECISION.with_name("composite_kfine_sensitivity.json")
OUT = ROOT / "results/ternary_carbonate_local_stress_v1"
GRID = 16


def read_mask(entry, grid=GRID):
    path = MASK_DIR / entry["voxel_file"]
    if sha(path) != entry["voxel_sha256"]:
        raise ValueError(f"Voxel digest differs: {entry['id']}")
    with np.load(path, allow_pickle=False) as raw:
        small = raw["phase_index_zyx"]
    if small.ndim != 3 or any(grid % width for width in small.shape):
        raise ValueError("Grid refinement must preserve the voxel geometry")
    mask = small
    for axis, width in enumerate(small.shape):
        mask = mask.repeat(grid // width, axis=axis)
    return mask


def local_stress(mask, tensor, load):
    effective, field = homogenize(mask, tensor, macroscopic_stress=load)
    equivalent = von_mises(field)
    beta = mask == 1
    carbonate_neighbor = next_to(mask, 2)
    regions = dict(
        LiF=mask == 0,
        beta_Li3N=beta,
        Li2CO3=mask == 2,
        beta_adjacent_to_carbonate=beta & carbonate_neighbor,
        beta_away_from_carbonate=beta & ~carbonate_neighbor,
    )
    region_stats = {}
    for label, selection in regions.items():
        region_stats[label] = dict(
            von_mises_GPa=statistics(equivalent, selection),
            normal_zz_GPa=statistics(field[:, :, 2], selection),
            shear_xz_absolute_GPa=statistics(np.abs(field[:, :, 4]), selection),
        )
    return float(1 / np.linalg.inv(effective)[2, 2]), region_stats, field


def main():
    geometry = MASK_DIR / "comparison.json"
    source = json.loads(geometry.read_bytes())
    sensitivity = json.loads(SENSITIVITY.read_bytes())
    if (sensitivity["source_precision_sha256"] != sha(PRECISION)
            or sensitivity["source_texture_sha256"] != sha(TEXTURE_RESULT)
            or sensitivity["source_geometry_sha256"] != sha(geometry)):
        raise ValueError("Sensitivity report uses different inputs")
    control, = [row for row in json.loads(PRECISION.read_bytes())["controls"] if row["variant"] == "kfine"]
    _, binding = load_textures()
    fit = control["full_tensor_comparison"]["control_fit"]
    if (control["closed_indices"] != list(range(24)) or not fit["accepted"]
            or binding["source_audit_sha256"] != control["baseline_audit_sha256"]):
        raise ValueError("Fine-grid carbonate tensor not bound to a verified source")
    carbonate = np.asarray(fit["C_raw_GPa"])
    carbonate = (carbonate + carbonate.T) / 2
    phases = source["phase_elastic_evidence"][:2]
    for phase in phases:
        if sha(ROOT / phase["source_audit_path"]) != phase["source_audit_sha256"]:
            raise ValueError("Background phase tensor provenance differs")
    background = np.array([phase["Cij_GPa"] for phase in phases])
    textures = {name: rotate_stiffness(carbonate, np.asarray(frame))
                for name, frame in binding["texture_frames_in_elastic_coordinates"].items()}
    targets = {(r["geometry"], r["texture"]): r["grids"][str(GRID)]["kfine_E_z_GPa"]
               for r in sensitivity["comparisons"]}
    fields, rows = {}, []
    for entry in source["designs"]:
        name = entry["id"]
        mask = read_mask(entry)
        fields[name + "_labels_zyx"] = mask
        if name == "binary_columns":
            cases = {"binary_reference": background}
        else:
            cases = {texture: np.array([*background, tensor]) for texture, tensor in textures.items()}
        for texture, tensors in cases.items():
            for load_name, load in LOADS.items():
                young, stats, field = local_stress(mask, tensors, load)
                if name != "binary_columns" and not np.isclose(young, targets[(name, texture)], rtol=1e-9, atol=0):
                    raise ValueError(f"Composite E_z failed to reproduce for {name}, {texture}")
                key = f"{name}_{texture}_{load_name}"
                fields[key] = field.reshape((*mask.shape, 8, 6)).astype(np.float32)
                rows.append(dict(geometry=name, texture=texture, load=load_name, E_z_GPa=young,
                                 regions=stats, stress_field_key=key, voxel_sha256=entry["voxel_sha256"]))
    expected = {(name, texture, load) for name, texture in [*targets, ("binary_columns", "binary_reference")]
                for load in LOADS}
    if len(rows) != len(expected) or {(r["geometry"], r["texture"], r["load"]) for r in rows} != expected:
        raise ValueError("Incomplete geometry, texture, or load coverage")
    OUT.mkdir(exist_ok=True)
    raw = OUT / "stress_fields.npz"
    np.savez_compressed(raw, **fields)
    report = dict(
        scope="Small-strain perfectly bonded periodic linear elasticity at unit applied stress. "
              "Regional statistics pool Gauss points. Adjacent voxels share a face with carbonate. "
              "Peak corner stresses depend on spatial resolution.",
        source_geometry_sha256=sha(geometry), fine_grid_tensor_manifest_sha256=control["manifest_sha256"],
        source_sensitivity_sha256=sha(SENSITIVITY), grid_zyx=[GRID] * 3, macroscopic_loads_GPa=LOADS,
        stress_component_order=["xx", "yy", "zz", "yz", "xz", "xy"], results=rows,
        local_field_sha256=sha(raw), fracture_toughness=None, interface_failure_stress=None,
    )
    (OUT / "local_stress.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"{len(rows)} geometry, texture and load combinations checked")


if __name__ == "__main__":
    main()
