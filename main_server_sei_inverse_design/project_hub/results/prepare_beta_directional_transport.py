"""Freeze aligned beta-Li3N transport tensors on both 12.5% connected masks."""

import hashlib
import json
import shutil
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
OLD = "beta_ionic_requirement_cpu_grid_v2"
NEW = "beta_directional_transport_v1"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = ROOT / "deployment" / OLD
    dest = ROOT / "deployment" / NEW
    cfg = json.loads((source / "manifest.json").read_bytes())
    experimental = ROOT / "deployment/sei_binary_texture_tilt_v1/manifest.json"
    prior = json.loads(experimental.read_bytes())
    case, = [r for r in cfg["cases"] if r["id"] == "binary_columns/binary_reference"]
    dest.mkdir(exist_ok=True)
    rows = []
    for design in prior["designs"]:
        topology = design["topology"]
        path = ROOT / "deployment/sei_binary_texture_tilt_v1" / design["voxel_file"]
        assert sha(path) == design["voxel_sha256"] and design["finite_face_connectivity_xyz"]["z"]
        if topology == "columns":
            with np.load(path, allow_pickle=False) as a, np.load(source / case["mask"], allow_pickle=False) as b:
                assert np.array_equal(a["phase_index_zyx"], b["phase_index_zyx"])
        mask = topology + ".npz"
        shutil.copyfile(path, dest / mask)
        for label, ratio in (("isotropic", [1, 1, 1]), ("through_c_fast", [1, .1, .1]),
                             ("through_c_slow", [1, 10, 10]), ("in_plane_c_slow", [1, 1, .1]),
                             ("in_plane_c_fast", [1, 1, 10])):
            rows.append(dict(case, id=f"{topology}/{label}", mask=mask,
                             beta_sigma_zyx_relative_to_z=ratio))
    shutil.copyfile(source / "network_solver.py", dest / "network_solver.py")
    name = "run_beta_ionic_requirement_cpu.py"
    shutil.copyfile(ROOT / "scripts" / name, dest / name)
    name = "run.sbatch"
    batch = (source / name).read_text().replace(OLD, NEW).replace("0-4%4", "0-9%4").replace(
        "sei_beta_sigma_grid", "sei_beta_directional").replace("SEI_beta_sigma_grid_", "SEI_beta_directional_")
    (dest / name).write_bytes(batch.encode())
    cfg.update(cases=rows, files={p.name: sha(p) for p in dest.iterdir() if p.name != "manifest.json"},
               inner_grids=[32, 48],
               scope="Positive diagonal conductivity scenarios with axis-aligned beta. Invert thickness-axis conductivity only.",
               source_geometry_manifest_sha256=sha(experimental),
               source_isotropic_manifest_sha256=sha(source / "manifest.json"))
    (dest / "manifest.json").write_bytes((json.dumps(cfg, indent=2, allow_nan=False) + "\n").encode())
    print(sha(dest / "manifest.json"))


if __name__ == "__main__":
    main()
