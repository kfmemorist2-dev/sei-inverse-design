"""Freeze stiffness inputs for a LiF [111] to [001] tilt sweep."""

import json
import shutil
from pathlib import Path

import numpy as np

from evaluate_sei_bridge_mechanics import rotate_stiffness
from recheck_SEI_binary_texture import ROOT, read, sha, write


BASE = ROOT / "deployment/sei_binary_texture_recheck_v1"
DEST = ROOT / "deployment/sei_binary_texture_tilt_v1"


def main():
    cfg = read(BASE / "manifest.json")
    proof = read(ROOT / "results/sei_binary_texture_recheck_v1/sei_binary_texture_recheck_200244.json")
    if proof["manifest_sha256"] != sha(BASE / "manifest.json"):
        raise ValueError("Source texture manifest changed")
    cfg["designs"] = [row for row in cfg["designs"] if row["beta_volume_fraction"] == .125
                      and row["finite_face_connectivity_xyz"]["z"]]
    if {row["topology"] for row in cfg["designs"]} != {"columns", "in_plane_ribbons"}:
        raise ValueError("Expected both verified 12.5 vol% masks")
    models = cfg["tensors"]
    lif, beta = np.asarray(models["aligned_reference"])
    beta_in_plane = np.asarray(models["LiF_001_beta_c_in_plane"][1])
    u = np.ones(3) / np.sqrt(3)
    z = np.array([0., 0., 1.])
    tangent = z - np.dot(z, u) * u
    tangent /= np.linalg.norm(tangent)
    x = np.array([1., -1., 0.]) / np.sqrt(2)
    terminal = np.rad2deg(np.arccos(np.dot(z, u)))
    cases = []
    for degrees in [*range(0, 55, 3), terminal]:
        tilt = np.deg2rad(degrees)
        normal = np.cos(tilt) * u + np.sin(tilt) * tangent
        y = np.cross(normal, x)
        for az in (0, 45):
            spin = np.deg2rad(az)
            axis_x = np.cos(spin) * x + np.sin(spin) * y
            basis = np.column_stack((axis_x, np.cross(normal, axis_x), normal))
            assert np.allclose(basis.T @ basis, np.eye(3)) and np.linalg.det(basis) > .999999
            rotated = rotate_stiffness(lif, basis)
            if degrees == 0 and az == 0:
                assert np.allclose(rotated, models["LiF_111_beta_c_through"][0], atol=1e-8)
            if degrees == terminal and az == 45:
                assert np.allclose(rotated, lif, atol=1e-8)
            for name, tensor in (("through", beta), ("in_plane", beta_in_plane)):
                key = f"tilt_{len(cases):03d}"
                models[key] = [rotated.tolist(), tensor.tolist()]
                cases.append(dict(key=key, tilt_from_111_deg=float(degrees), in_plane_azimuth_deg=az,
                                  beta_c_axis=name, LiF_film_normal=normal.tolist()))
    DEST.mkdir()
    names = {row["voxel_file"] for row in cfg["designs"]}
    names.update(("homogenize_sei_voxels.py", "optimize_sei_composites.py", "recheck_SEI_binary_texture.py"))
    for name in names:
        if sha(BASE / name) != cfg["files"][name]:
            raise ValueError(f"Frozen input changed: {name}")
        (DEST / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(BASE / name, DEST / name)
    batch = (BASE / "run.sbatch").read_text().replace("sei_binary_texture_recheck_v1", DEST.name)
    batch = batch.replace("job-name=sei_binary_texture", "job-name=sei_LiF_tilt").replace(
        "logs/sei_binary_texture_", "logs/sei_LiF_tilt_")
    (DEST / "run.sbatch").write_bytes(batch.encode())
    cfg.update(files={name: sha(DEST / name) for name in names | {"run.sbatch"}},
               angle_cases=cases, source_texture_manifest_sha256=sha(BASE / "manifest.json"))
    write(DEST / "manifest.json", cfg)
    print(json.dumps(dict(cases=len(cases), mask_count=len(cfg["designs"]), manifest_sha256=sha(DEST / "manifest.json"))))


if __name__ == "__main__":
    main()
