"""Re-evaluate the same binary voxel masks with orientation-resolved input tensors."""

import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np

from homogenize_sei_voxels import homogenize
from optimize_sei_composites import stiffness


ROOT = Path(__file__).resolve().parents[1]
JOINT = "results/joint_SEI_voxel_evidence_v1.json"
REFERENCE = "results/ternary_LiF_beta_Li3N_Li2O_v1/comparison.json"
ISOTROPIC = "results/composite_design_v1/summary.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def read(path):
    return json.loads(path.read_bytes())


def prepare(package):
    from screen_ternary_oxide_location import orientation_cases

    package.mkdir(parents=True)
    source = read(ROOT / JOINT)
    anisotropic = read(ROOT / REFERENCE)["phase_elastic_evidence"]
    phases = read(ROOT / ISOTROPIC)["phases"]
    inputs = [ROOT / p for p in (JOINT, REFERENCE, ISOTROPIC)]
    for phase in anisotropic[:2]:
        path = ROOT / phase["source_audit_path"]
        if sha(path) != phase["source_audit_sha256"]:
            raise ValueError("Elastic source audit changed")
        inputs.append(path)
    tensor = np.array([row["Cij_GPa"] for row in anisotropic])
    orientations = {"aligned_reference": tensor}
    orientations.update(orientation_cases(tensor))
    isotropic = [phases[row["phase_id"]] for row in anisotropic[:2]]
    matrices = {name: value[:2].tolist() for name, value in orientations.items()}
    matrices["legacy_VRH_isotropic"] = [stiffness(r["B_GPa"], r["G_GPa"]).tolist() for r in isotropic]
    for row in source["designs"]:
        path = ROOT / "results/sei_expanded_composite_v2" / row["voxel_file"]
        target = package / row["voxel_file"]
        target.parent.mkdir(parents=True, exist_ok=True)
        if sha(path) != row["voxel_sha256"]:
            raise ValueError("Mask changed")
        shutil.copyfile(path, target)
    for name in ("homogenize_sei_voxels.py", "optimize_sei_composites.py", Path(__file__).name):
        shutil.copyfile(ROOT / "scripts" / name, package / name)
    checksums = {p.relative_to(package).as_posix(): sha(p) for p in package.rglob("*") if p.is_file()}
    write(package / "manifest.json", dict(sources={p.relative_to(ROOT).as_posix(): sha(p) for p in inputs},
          files=checksums, designs=source["designs"], tensors=matrices,
          E_gate_GPa=source["criteria"]["inner_E_z_min_GPa"]))


def solve(package, output):
    job = int(os.environ["SLURM_JOB_ID"])
    manifest = package / "manifest.json"
    cfg = read(manifest)
    for name, digest in cfg["files"].items():
        if sha(package / name) != digest:
            raise ValueError(f"Frozen input changed: {name}")
    rows = []
    for case in cfg["designs"]:
        with np.load(package / case["voxel_file"], allow_pickle=False) as payload:
            mask = payload["phase_index_zyx"]
        if mask.shape != (8, 8, 8) or set(np.unique(mask)) != {0, 1}:
            raise ValueError("Unexpected binary voxel input")
        if mask.mean() != case["beta_volume_fraction"]:
            raise ValueError("Volume fraction changed")
        models = {}
        for name, tensors in cfg["tensors"].items():
            effective = homogenize(mask, np.asarray(tensors))
            if np.linalg.eigvalsh(effective).min() <= 0:
                raise ValueError("Effective stiffness lost positive definiteness")
            moduli = 1 / np.diag(np.linalg.inv(effective))[:3]
            models[name] = dict(E_xyz_GPa=moduli.tolist(), Cij_GPa=effective.tolist(),
                                passes_E_z=bool(moduli[2] >= cfg["E_gate_GPa"]))
        if not np.allclose(models["legacy_VRH_isotropic"]["E_xyz_GPa"], case["E_xyz_GPa"],
                           rtol=0, atol=1e-8):
            raise ValueError("Legacy calculation did not reproduce")
        rows.append(dict(design=case["design_id"], topology=case["topology"],
                         beta_volume_fraction=case["beta_volume_fraction"],
                         beta_spans_thickness=case["finite_face_connectivity_xyz"]["z"], models=models))
    write(output, dict(job=job, manifest_sha256=sha(manifest), E_gate_GPa=cfg["E_gate_GPa"],
                       scope="Perfectly bonded anisotropic linear elasticity; sampled uniform crystal textures.",
                       fully_qualified_candidates=[], results=rows))


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare(Path(sys.argv[2]))
    elif sys.argv[1] == "solve":
        solve(Path(__file__).resolve().parent, Path(sys.argv[2]))
    else:
        raise ValueError("Expected prepare or solve")
