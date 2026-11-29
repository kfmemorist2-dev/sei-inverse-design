"""Recover conventional cubic directions for the audited Li and Ag references."""

import hashlib
import io
import json
import sys
import tempfile
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.io import read
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from audit_Ag_native_halfstep_20261115 import replay
from evaluate_sei_bridge_mechanics import rotate_stiffness
from native_elastic_contract import read_native_tensor


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from sei import directional_young, vrh


OUT = ROOT / "results/metal_reference_cubic_directions_v1.json"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def cubic_basis(payload, group):
    atoms = read(io.StringIO(payload.decode()), format="vasp")
    analyzer = SpacegroupAnalyzer(AseAtomsAdaptor.get_structure(atoms), symprec=1e-5)
    if analyzer.get_space_group_number() != group:
        raise ValueError("Unexpected metal reference space group")
    axes = []
    for operation in analyzer.get_point_group_operations(cartesian=True):
        rot = operation.rotation_matrix
        if not np.isclose(np.linalg.det(rot), 1.) or not np.isclose(np.trace(rot), 1.):
            continue
        _, _, vh = np.linalg.svd(rot - np.eye(3))
        axis = vh[-1]
        if not any(abs(axis @ old) > 1 - 1e-8 for old in axes):
            axes.append(axis)
    basis = np.asarray(axes).T
    if basis.shape != (3, 3) or not np.allclose(basis.T @ basis, np.eye(3), atol=1e-8, rtol=0):
        raise ValueError("Could not identify cubic fourfold axes")
    if np.linalg.det(basis) < 0:
        basis[:, -1] *= -1
    return basis


def read_tensor(payload):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "OUTCAR"
        path.write_bytes(payload)
        return read_native_tensor(path)


def cubic_properties(tensor, basis):
    rotated = rotate_stiffness((tensor + tensor.T) / 2, basis)
    c11, c12, c44 = (float(np.mean(values)) for values in (
        np.diag(rotated)[:3], rotated[:3, :3][np.triu_indices(3, 1)], np.diag(rotated)[3:],
    ))
    cubic = np.zeros((6, 6))
    cubic[:3, :3] = c12
    np.fill_diagonal(cubic, [c11] * 3 + [c44] * 3)
    residual = float(np.max(np.abs(rotated - cubic)))
    if residual > .01:
        raise ValueError("Tensor differs from cubic form beyond raw output precision")
    compliance = np.linalg.inv(cubic)
    coefficient = compliance[0, 0] - compliance[0, 1] - .5 * compliance[3, 3]
    directions = {}
    for label, vector in (("100", [1, 0, 0]), ("110", [1, 1, 0]), ("111", [1, 1, 1])):
        normal = np.asarray(vector) / np.linalg.norm(vector)
        product_sum = np.sum((normal[:, None] ** 2 * normal[None, :] ** 2)[np.triu_indices(3, 1)])
        analytical = 1 / (compliance[0, 0] - 2 * coefficient * product_sum)
        actual = directional_young(rotated, normal)
        if not np.isclose(actual, analytical, rtol=.002, atol=0):
            raise ValueError("Conventional-direction Young modulus disagrees with cubic compliance")
        directions[label] = dict(E_GPa=actual, Cartesian_direction=(basis @ normal).tolist())
    return dict(C11_GPa=c11, C12_GPa=c12, C44_GPa=c44, Cprime_GPa=(c11 - c12) / 2,
                zener_anisotropy=2 * c44 / (c11 - c12), max_cubic_projection_residual_GPa=residual,
                VRH_E_GPa=vrh(rotated)["E_GPa"], directions=directions)


def main():
    results = ROOT / "results"
    li_report = results / "bulk_directional_elastic_v2/analysis.json"
    li, = (row for row in json.loads(li_report.read_bytes())["materials"] if row["phase"] == "Li")
    archive = results / "server_bundles" / li["source_archive"]["file"]
    if sha(archive.read_bytes()) != li["source_archive"]["sha256"]:
        raise ValueError("Li archive differs from the independent raw audit")
    with ZipFile(archive) as raw:
        base = "campaigns/bulk_pilot_v1/Li/"
        lattice = raw.read(base + "elastic_halfstep/POSCAR")
        li_tensors = []
        for record in li["raw_evidence"]:
            prefix = base + record["stage"] + "/"
            payload = raw.read(prefix + "OUTCAR")
            if (sha(payload) != record["OUTCAR_sha256"]
                    or sha(raw.read(prefix + "vasprun.xml")) != record["XML_sha256"]
                    or raw.read(prefix + "POSCAR") != lattice):
                raise ValueError("Li audit and raw tensor inputs differ")
            li_tensors.append(read_tensor(payload))
    ag_dir = results / "Ag_native_terminal_raw_20261115"
    ag_report = ag_dir / "halfstep_source_bound_audit.json"
    ag = json.loads(ag_report.read_bytes())
    if not ag["native_halfstep_raw_comparison_passed"] or replay() != ag:
        raise ValueError("Ag half-step proof did not replay")
    manifest = json.loads((ROOT / "deployment/Ag_native_GPU_halfstep_QA_v1/manifest.json").read_bytes())
    ag_archive = results / "server_bundles" / manifest["records"][0]["source_CPU_archive"]["file"]
    with ZipFile(ag_archive) as raw:
        original = raw.read("campaigns/bulk_pilot_v1/Ag/elastic/OUTCAR")
    half = (ag_dir / "OUTCAR").read_bytes()
    if sha(original) != ag["reference_OUTCAR_sha256"] or sha(half) != ag["actual_OUTCAR_sha256"]:
        raise ValueError("Ag OUTCAR differs from the retained audit")
    rows = []
    for name, group, parent, tensors in (
        ("Li", 229, lattice, li_tensors),
        ("Ag", 225, (ag_dir / "POSCAR").read_bytes(), [read_tensor(original), read_tensor(half)]),
    ):
        basis = cubic_basis(parent, group)
        before, after = (cubic_properties(c, basis) for c in tensors)
        sensitivity = {key: abs(after["directions"][key]["E_GPa"] - old["E_GPa"]) / after["directions"][key]["E_GPa"]
                       for key, old in before["directions"].items()}
        rows.append(dict(metal=name, spacegroup=group, original_step=before, half_step=after,
                         directional_relative_displacement_change=sensitivity))
    output = dict(scope="Conventional cubic directions of the retained zero-pressure metal references. "
                  "Li uses two historical native displacements. Ag compares archived original and V100 half-step "
                  "runs, so displacement and backend differences are joint effects.",
                  source_audits={p.relative_to(ROOT).as_posix(): sha(p.read_bytes()) for p in (li_report, ag_report)},
                  archival_sources=[p.relative_to(ROOT).as_posix() for p in (archive, ag_archive)],
                  metals=rows, pressure_sensitivity_verified=False, electrochemical_mechanics_validated=False)
    OUT.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in rows:
        print(row["metal"], row["half_step"], row["directional_relative_displacement_change"])


if __name__ == "__main__":
    main()
