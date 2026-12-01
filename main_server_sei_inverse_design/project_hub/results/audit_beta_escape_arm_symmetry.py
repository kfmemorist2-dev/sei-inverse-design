"""Test whether the two P40 escape seeds and partial trajectories are symmetry partners."""

import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from scipy.optimize import linear_sum_assignment


ROOT = Path(__file__).resolve().parents[1]
CASE = "beta_Li3N_negative_direction_escape_GPU_v1_P40"
PACKAGE = ROOT / "deployment" / CASE
RAW = ROOT / "results/beta_escape_P40_live_20261124"
OUT = ROOT / "results/beta_Li3N_escape_arm_symmetry_v1.json"
PERFECT = ROOT / "deployment/polymorph_vacancy_endpoints_v1/beta_Li3N_ideal_class0/perfect_reference_POSCAR"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def max_distances(left, right, cell):
    _, distances = find_mic(left - right, cell, pbc=True)
    return float(max(distances))


def assignment(transformed, reference, cell, symbols):
    _, distances = find_mic(
        (transformed[:, None] - reference[None, :]).reshape(-1, 3), cell, pbc=True,
    )
    distance = distances.reshape((len(symbols), len(symbols)))
    species = np.asarray(symbols)
    distance[species[:, None] != species[None, :]] = np.inf
    rows, cols = linear_sum_assignment(distance)
    if not np.array_equal(rows, np.arange(len(symbols))):
        raise ValueError("Incomplete symmetry atom map")
    return cols, float(max(distance[rows, cols]))


def matched_point(side, label, point, manifest):
    job, case = side["worker_job"], side["branch"]
    receipt = json.loads((RAW / f"job{job}.json").read_bytes())
    data = (RAW / f"job{job}.zip").read_bytes()
    if not receipt["live_checkpoint"] or sha(data) != receipt["sha256"]:
        raise ValueError("Live checkpoint hash differs")
    with ZipFile(io.BytesIO(data)) as archive:
        if archive.read(f"deployment/{CASE}/manifest.json") != manifest:
            raise ValueError("Live checkpoint package differs")
        name = f"campaigns/{CASE}/{case}/job_{job}/{label}/vasprun.xml"
        xml = archive.read(name)
    if sha(xml) != point["XML_sha256"]:
        raise ValueError("Parsed frame differs from independently replayed frame")
    return read(io.BytesIO(xml), format="vasp-xml")


def main():
    raw_audit = RAW / "analysis.json"
    audit = json.loads(raw_audit.read_bytes())
    sides = {r["branch"]: r for r in audit["audited"].values()}
    neg, pos = (sides[k] for k in ("negative_escape", "positive_escape"))
    manifest = (PACKAGE / "manifest.json").read_bytes()
    cfg = json.loads(manifest)
    for name in ("center_POSCAR", "direction.json", "positive_escape/POSCAR", "negative_escape/POSCAR"):
        if sha((PACKAGE / name).read_bytes()) != cfg["files"][name]:
            raise ValueError("Frozen branch configuration changed")
    cell = read(PACKAGE / "center_POSCAR", format="vasp")
    lattice = cell.cell.array
    center = cell.get_scaled_positions(wrap=False)
    direction = np.array(json.loads((PACKAGE / "direction.json").read_bytes()))
    crystal = Structure.from_file(PERFECT)
    if not np.allclose(crystal.lattice.matrix, lattice, atol=1e-7, rtol=0):
        raise ValueError("Perfect reference and charged seed have different cells")
    symmetry = SpacegroupAnalyzer(crystal, symprec=1e-4)
    seeds = {key: read(PACKAGE / key / "POSCAR", format="vasp") for key in sides}
    candidates = []
    for op in symmetry.get_symmetry_operations(cartesian=False):
        mapped = op.operate_multi(center) @ lattice
        permutation, center_error = assignment(mapped, cell.positions, lattice, cell.get_chemical_symbols())
        if center_error > .005:
            continue
        cart = lattice.T @ op.rotation_matrix @ np.linalg.inv(lattice.T)
        if not np.allclose(cart @ cart.T, np.eye(3), atol=1e-8, rtol=0):
            raise ValueError("Symmetry operation is not Cartesian orthogonal")
        error = float(np.linalg.norm(direction @ cart.T + direction[permutation]))
        shifted = op.operate_multi(seeds["negative_escape"].get_scaled_positions(wrap=False)) @ lattice
        seed_error = max_distances(shifted, seeds["positive_escape"].positions[permutation], lattice)
        candidates.append((seed_error, error, center_error, op, cart, permutation))
    if not candidates:
        raise ValueError("No symmetry operation maps the charged center onto itself")
    seed_error, direction_error, center_error, op, cart, permutation = min(candidates, key=lambda x: x[:3])
    checks = []
    for a, b in zip(neg["raw_checks"], pos["raw_checks"], strict=True):
        if a["label"] != b["label"]:
            raise ValueError("Expected identical completed chunk labels")
        left, right = (matched_point(row, check["label"], check, manifest)
                       for row, check in ((neg, a), (pos, b)))
        shifted = op.operate_multi(left.get_scaled_positions(wrap=False)) @ lattice
        checks.append(dict(
            chunk=a["label"],
            max_transformed_coordinate_residual_A=max_distances(shifted, right.positions[permutation], lattice),
            max_transformed_force_component_residual_eV_A=float(
                np.max(np.abs(left.get_forces() @ cart.T - right.get_forces()[permutation]))
            ),
            signed_positive_minus_negative_energy_eV=b["energy_eV"] - a["energy_eV"],
        ))
    report = dict(
        scope="Frozen matched-charge seeds and independently closed partial GPU relaxations. "
              "Finite residuals are reported without declaring a duplicate final basin.",
        p40_array=498, source_live_audit_sha256=sha(raw_audit.read_bytes()), frozen_manifest_sha256=sha(manifest),
        perfect_reference_sha256=sha(PERFECT.read_bytes()), symmetry_operations_preserving_center_within_5mA=len(candidates),
        best_operation_fractional_rotation=op.rotation_matrix.tolist(), best_operation_fractional_translation=op.translation_vector.tolist(),
        atom_permutation=permutation.tolist(), center_residual_A=center_error,
        direction_reversal_residual_norm=direction_error, signed_seed_residual_A=seed_error,
        closed_chunk_comparison=checks, both_endpoints_converged=False, identical_final_basin_proven=False,
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({k: report[k] for k in ("center_residual_A", "direction_reversal_residual_norm",
                                             "signed_seed_residual_A", "closed_chunk_comparison")}))


if __name__ == "__main__":
    main()
