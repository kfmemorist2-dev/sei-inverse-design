"""Compare phase stresses across carbonate contents at two LiF textures."""

import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np

from homogenize_sei_voxels import homogenize


ROOT = Path(__file__).resolve().parents[1]
CASE = "sei_carbonate_texture_stress_v1"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def write(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def prepare(package):
    from screen_ternary_carbonate_local_stress import (
        GRID, LOADS, MASK_DIR, OUT, PRECISION, SENSITIVITY, TEXTURE_RESULT,
        load_textures, rotate_stiffness,
    )

    geometry = MASK_DIR / "comparison.json"
    spec = read(geometry)
    sensitivity = read(SENSITIVITY)
    assert sensitivity["source_geometry_sha256"] == sha(geometry)
    assert sensitivity["source_precision_sha256"] == sha(PRECISION)
    assert sensitivity["source_texture_sha256"] == sha(TEXTURE_RESULT)
    control, = [row for row in read(PRECISION)["controls"] if row["variant"] == "kfine"]
    fit = control["full_tensor_comparison"]["control_fit"]
    _, binding = load_textures()
    assert len(control["closed_indices"]) == 24 and fit["accepted"]
    assert binding["source_audit_sha256"] == control["baseline_audit_sha256"]
    carbonate = np.asarray(fit["C_raw_GPa"])
    texture = "fast_axis_through_film"
    carbonate = rotate_stiffness((carbonate + carbonate.T) / 2, np.asarray(
        binding["texture_frames_in_elastic_coordinates"][texture]))
    lif_row, beta_row = spec["phase_elastic_evidence"][:2]
    assert all(sha(ROOT / row["source_audit_path"]) == row["source_audit_sha256"] for row in (lif_row, beta_row))
    lif, beta = (np.asarray(row["Cij_GPa"]) for row in (lif_row, beta_row))
    z = np.ones(3) / np.sqrt(3)
    x = np.array([1., -1., 0.]) / np.sqrt(2)
    lif_111 = rotate_stiffness(lif, np.column_stack((x, np.cross(z, x), z)))
    baseline_file = OUT / "local_stress.json"
    baseline = read(baseline_file)
    assert baseline["source_geometry_sha256"] == sha(geometry)
    assert baseline["source_sensitivity_sha256"] == sha(SENSITIVITY)
    entries = [r for r in spec["designs"] if r["id"] == "binary_columns" or r["id"].startswith("oxide_in_matrix_")]
    assert len(entries) == 4 and all(row["beta_spans_thickness"] for row in entries)
    package.mkdir()
    rows = []
    for row in entries:
        name = row["id"]
        mask = MASK_DIR / row["voxel_file"]
        assert sha(mask) == row["voxel_sha256"]
        shutil.copyfile(mask, package / mask.name)
        expected = {r["load"]: r["E_z_GPa"] for r in baseline["results"]
                    if r["geometry"] == name and r["texture"] in (texture, "binary_reference")}
        assert set(expected) == set(LOADS)
        rows.append(dict(id=name, mask=mask.name, fractions=row["phase_fractions"], baseline_E_z=expected))
    for name in ("homogenize_sei_voxels.py", "optimize_sei_composites.py", Path(__file__).name):
        shutil.copyfile(ROOT / "scripts" / name, package / name)
    sources = [geometry, PRECISION, SENSITIVITY, TEXTURE_RESULT, baseline_file]
    write(package / "manifest.json", dict(
        cases=rows, grid=GRID, loads=LOADS,
        tensors={"LiF_001": np.array([lif, beta, carbonate]).tolist(),
                 "LiF_111": np.array([lif_111, beta, carbonate]).tolist()},
        files={file.name: sha(file) for file in package.iterdir()},
        sources={p.relative_to(ROOT).as_posix(): sha(p) for p in sources},
    ))


def compute(package, output):
    job = int(os.environ["SLURM_JOB_ID"])
    cfg = read(package / "manifest.json")
    assert all(sha(package / name) == digest for name, digest in cfg["files"].items())
    rows, fields = [], {}
    for case in cfg["cases"]:
        with np.load(package / case["mask"], allow_pickle=False) as payload:
            mask = payload["phase_index_zyx"]
        assert np.array_equal(np.bincount(mask.ravel(), minlength=3)/mask.size, case["fractions"])
        for axis, n in enumerate(mask.shape):
            assert cfg["grid"] % n == 0
            mask = mask.repeat(cfg["grid"] // n, axis=axis)
        for texture, tensor in cfg["tensors"].items():
            for load_no, (load_name, load) in enumerate(cfg["loads"].items()):
                effective, field = homogenize(mask, np.asarray(tensor), macroscopic_stress=load)
                young = float(1 / np.linalg.inv(effective)[2, 2])
                assert np.allclose(np.mean(field, axis=(0, 1)), load, atol=1e-8, rtol=0)
                if texture == "LiF_001":
                    assert np.isclose(young, case["baseline_E_z"][load_name], atol=1e-8, rtol=0)
                beta = field[mask.ravel() == 1]
                stress = beta[..., [[0, 5, 4], [5, 1, 3], [4, 3, 2]]]
                principal = np.linalg.eigvalsh(stress)[..., -1]
                key = f"{case['id']}_{texture}_{load_no}"
                fields[key] = field.astype(np.float32)
                rows.append(dict(case=case["id"], texture=texture, load=load_name, E_z_GPa=young,
                                 beta_principal_tension_p95_GPa=float(np.quantile(principal, .95)),
                                 beta_abs_xz_p95_GPa=float(np.quantile(np.abs(beta[..., 4]), .95)), field=key))
    assert len(rows) == 16
    fields_path = output.with_suffix(".npz")
    np.savez_compressed(fields_path, **fields)
    write(output, dict(job=job, manifest_sha256=sha(package / "manifest.json"),
                       field_sha256=sha(fields_path), rows=rows, fracture_toughness=None))


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare(Path(sys.argv[2]))
    elif sys.argv[1] == "solve":
        compute(Path(__file__).resolve().parent, Path(sys.argv[2]))
    else:
        raise ValueError("Expected prepare or solve")
