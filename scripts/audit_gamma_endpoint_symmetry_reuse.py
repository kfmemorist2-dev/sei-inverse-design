"""Find exact vacancy-site equivalences in the gamma supercell and its k mesh."""

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from scipy.optimize import linear_sum_assignment

from audit_vacancy_endpoints import identify_vacancy

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "deployment/polymorph_vacancy_endpoints_v1"
RECOVERY = ROOT / "deployment/gamma_Li3PO4_endpoint_node_fail_recovery_20261118"
GRAPH = ROOT / "results/phosphate_polymorph_hop_coverage_v1.json"
OUT = ROOT / "results/gamma_Li3PO4_endpoint_symmetry_reuse_v1.json"
SHELL_TOLERANCE_A = 1e-5


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def bound(path, expected):
    payload = path.read_bytes()
    if sha(payload) != expected:
        raise ValueError(f"Changed immutable input: {path}")
    return payload


def geometry(perfect, points, species):
    cost = perfect.lattice.get_all_distances(points, perfect.frac_coords)
    cost[species[:, None] != species] = np.inf
    row, col = linear_sum_assignment(cost)
    if not np.array_equal(row, np.arange(len(perfect))):
        raise ValueError("Unexpected mapping row order")
    return col, float(cost[row, col].max())


def gamma_maps(perfect, mesh):
    species = np.array([site.specie.symbol for site in perfect])
    grid = np.array(list(itertools.product(*(range(component) for component in mesh))))
    operations = SpacegroupAnalyzer(perfect, symprec=1e-4).get_symmetry_operations()
    records = []
    for operation in operations:
        integer = np.rint(operation.rotation_matrix).astype(int)
        if not np.allclose(integer, operation.rotation_matrix, atol=1e-10, rtol=0):
            continue
        reciprocal = (grid / mesh) @ np.linalg.inv(integer)
        mapped = reciprocal * mesh
        if not np.allclose(mapped, np.rint(mapped), atol=1e-9, rtol=0):
            continue
        reordered = np.rint(mapped).astype(int) % mesh
        if len(np.unique(reordered, axis=0)) != len(grid):
            raise ValueError("A reciprocal mesh mapping must be bijective")
        transformed = operation.operate_multi(perfect.frac_coords)
        permutation, residual = geometry(perfect, transformed, species)
        if residual <= SHELL_TOLERANCE_A:
            # Fractional row vectors transform with R.T. Forces use the
            # corresponding orthogonal Cartesian operator on column vectors.
            lattice = perfect.lattice.matrix
            rotation = lattice.T @ integer @ np.linalg.inv(lattice.T)
            if not np.allclose(rotation.T @ rotation, np.eye(3), atol=1e-8, rtol=0):
                raise ValueError("Rounded fractional operation is not a Cartesian isometry")
            records.append(dict(
                fractional_rotation=integer.tolist(), fractional_shift=operation.translation_vector.tolist(),
                cartesian_rotation=rotation.tolist(), pristine_atom_permutation=permutation.tolist(),
                maximum_pristine_site_residual_A=residual, identical_gamma_mesh=True,
            ))
    if not records:
        raise ValueError("No exact symmetry operators for the charged-vacancy parent geometry")
    return records


def main():
    m = (INPUT / "manifest.json").read_bytes()
    source = json.loads(m)
    cfg = json.loads((RECOVERY / "manifest.json").read_bytes())
    proof = json.loads(GRAPH.read_bytes())
    gamma, = [row for row in proof["phases"].values() if row["phase"] == "gamma_Li3PO4"]
    wanted = [1, 2, 3]
    phase_def, = [row for row in source["phases"] if row["phase"] == "gamma_Li3PO4"]
    if phase_def["parent_CONTCAR_sha256"] != gamma["parent_CONTCAR_sha256"]:
        raise ValueError("Coverage report and endpoints use different pristine gamma structures")
    if not any(set(wanted) == set(row["classes"]) and row["graph"]["single_connected_lifted_periodic_graph"]
               for row in gamma["periodic_geometry"]["smallest_connected_class_set_proofs"]):
        raise ValueError("Check the indispensable gamma connectivity classes")
    perfect_raw = bound(RECOVERY / "perfect_reference_POSCAR", cfg["files"]["perfect_reference_POSCAR"])
    perfect = Structure.from_str(perfect_raw.decode(), fmt="poscar")
    mesh = np.array(phase_def["defect_kmesh"])
    if mesh.tolist() != cfg["metadata"]["kmesh"] or phase_def["supercell"]["diagonal"] != [2, 2, 1]:
        raise ValueError("The active relaxation and endpoint models use different cells or mesh")
    operations = gamma_maps(perfect, mesh)
    cases = []
    for row in source["cases"]:
        if row["phase"] != "gamma_Li3PO4" or row["class_index"] not in [0, *wanted]:
            continue
        label = row["case"]
        pristine = bound(INPUT / label / "perfect_reference_POSCAR", row["files"]["perfect_reference_POSCAR"])
        if pristine != perfect_raw:
            raise ValueError("Endpoint model does not use the common perfect ion cell")
        links = []
        for side in ("initial", "final"):
            name = f"{side}/POSCAR"
            seed = bound(INPUT / label / name, row["files"][name])
            match = identify_vacancy(perfect, Structure.from_str(seed.decode(), fmt="poscar"))
            vacancy = match["vacancy_site_in_pristine"]
            expected = row["pristine_vacancy_index"] if side == "initial" else row["final_vacancy_index"]
            if (vacancy != expected or match["Li_assignment_max_A"] > SHELL_TOLERANCE_A
                    or (side == "initial" and sha(seed) != cfg["files"]["initial_static/POSCAR"])):
                raise ValueError("Prepared path vacancy endpoint differs from the audited geometry")
            links.append(vacancy)
        cases.append(dict(class_index=row["class_index"], initial=links[0], final=links[1],
                          moving_Li_index=row["moving_Li_index_after_vacancy"],
                          original_Li_displacement_A=row["moving_Li_displacement_A"]))
    if len(cases) != 4:
        raise ValueError("Expected four registered gamma representative paths")
    sites = sorted({row[side] for row in cases for side in ("initial", "final")})
    canonical = {}
    certificates = {}
    for site in sites:
        eligible = [op for op in operations if op["pristine_atom_permutation"][site] in sites]
        owner = min(op["pristine_atom_permutation"][site] for op in eligible)
        certificate = min((op for op in eligible if op["pristine_atom_permutation"][site] == owner),
                          key=lambda op: op["maximum_pristine_site_residual_A"])
        canonical[site] = owner
        certificates[site] = certificate
    for row in cases:
        row.update(initial_canonical_site=canonical[row["initial"]], final_canonical_site=canonical[row["final"]])
    result = dict(
        source_graph_sha256=sha(GRAPH.read_bytes()), endpoint_preparation_manifest_sha256=sha(m),
        recovery_manifest_sha256=sha((RECOVERY / "manifest.json").read_bytes()), pristine_SHA256=sha(perfect_raw),
        supercell=phase_def["supercell"]["diagonal"], mesh=mesh.tolist(), migration_classes_needed=wanted,
        geometry_operations_passing_tolerance=len(operations), parent_site_residual_tolerance_A=SHELL_TOLERANCE_A,
        raw_endpoint_sites_zero_based=sites, canonical_vacancy_sites_zero_based=canonical,
        geometry_certificates_to_representative=certificates, representative_paths=cases,
        no_additional_endpoint_job_submitted=True, DFT_force_and_energy_reuse_validated=False,
        scope="Exact pristine periodic supercell and reciprocal-mesh symmetries. The maps permit a future "
              "rotated relaxed endpoint to be tested with independent energy/force parity checks. They do not "
              "identify kinetic saddle equivalence, or prove that the relaxed defect has a unique local minimum.",
    )
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(dict(sites=canonical, operation_count=len(operations))))


if __name__ == "__main__":
    main()
