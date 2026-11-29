"""Bind the 80-atom Li2S path to the complete geometric nearest-hop shell."""

import hashlib
import io
import json
import sqlite3
import zipfile
from contextlib import closing
from pathlib import Path

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.core import Structure
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from scipy.optimize import linear_sum_assignment

from audit_carbonate_verified_hop_graph import DB, ROOT, directions
from audit_defect_path_symmetry import mesh_preserved, permutation_for
from audit_LiF_actual_periodic_graph_v1 import destination
from audit_vacancy_endpoints import identify_vacancy
from build_Li_hop_networks import canonical
from crystal_migration_ingest import require_complete_controls
from periodic_graph_contract import periodic_connectivity
from periodic_path_geometry import continuous_atom_path

CALCULATION = "DFT:NEB:Li2S_size_NEB_V100_v2_20261105"
OUT = ROOT / "results/Li2S_80atom_periodic_graph_v1.json"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def checked(path, digest):
    payload = path.read_bytes()
    if sha(payload) != digest:
        raise ValueError(f"Input identity differs: {path}")
    return payload


def read_source():
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as db:
        phase, audit_file, digest, prov = db.execute(
            """SELECT single_phase_id, source_audit_path, source_audit_sha256, provenance_json
               FROM calculation_record WHERE id=?""", (CALCULATION,),
        ).fetchone()
        barriers = {key: json.loads(value) for key, value in db.execute(
            """SELECT quantity,value_json FROM property_observation
               WHERE calculation_id=? AND quantity LIKE '%path_barrier_eV'""", (CALCULATION,),
        )}
    audit = json.loads(checked(ROOT / audit_file, digest))
    assert phase == "COD:9009060" and audit["full_pilot_force_gate_accepted"]
    assert not audit["size_convergence"] and not audit["complete_kinetic_network"]
    for side in ("forward", "reverse"):
        assert np.isclose(audit[f"{side}_barrier_eV"], barriers[f"{side}_path_barrier_eV"], atol=1e-10, rtol=0)
    controls = json.loads(prov)["mixed_frozen_controls_actual_identity_audit"]
    raw_controls = json.loads(checked(ROOT / controls["audit"], controls["audit_sha256"]))
    require_complete_controls(raw_controls)
    assert not raw_controls["reoptimized_NEB_at_stronger_settings"]
    checkpoint = audit["source_checkpoint"]
    archive_path, = (ROOT / "results/dedicated_checkpoints").glob("*/" + checkpoint["local_file"])
    assert archive_path.stat().st_size == checkpoint["bytes"]
    with zipfile.ZipFile(io.BytesIO(checked(archive_path, checkpoint["sha256"]))) as raw:
        prefix = "campaigns/dedicated_charged_NEB_v1/" + audit["job"] + "/"
        trajectory = raw.read(prefix + "climb.traj")
        assert sha(trajectory) == audit["source_climb_trajectory_sha256"]
        for item in audit["raw_checks"]:
            nested = raw.read(item["raw_call"])
            assert sha(nested) == item["raw_call_sha256"]
            with zipfile.ZipFile(io.BytesIO(nested)) as call:
                name, = [member for member in call.namelist() if Path(member).name == "vasprun.xml"]
                assert sha(call.read(name)) == item["XML_sha256"]
    retained = (ROOT / audit_file).parent / "climb.traj"
    assert retained.read_bytes() == trajectory
    return audit, archive_path, trajectory, dict(
        calculation_id=CALCULATION, audit_path=audit_file, audit_sha256=digest,
        trajectory_sha256=sha(trajectory), archive_sha256=checkpoint["sha256"],
        frozen_control_evidence=controls, specified_path_barriers_eV=barriers,
    )


def directed_shell(parent, lithium, distance):
    positions = parent.frac_coords[lithium]
    shell = set()
    shortest = np.inf
    for i in lithium:
        near = parent.lattice.get_points_in_sphere(positions, parent[i].coords, distance + 1e-5)
        for _, radius, j, image in near:
            if radius < 1e-6:
                continue
            shortest = min(shortest, radius)
            if abs(radius - distance) <= 1e-6:
                shell.add(canonical(i, lithium[j], image))
    if not np.isclose(shortest, distance, atol=1e-6, rtol=0):
        raise ValueError("Audited hop does not match the shortest complete pristine shell")
    return shell


def equivalent_endpoints(reference, initial, final, i, j, mesh):
    residuals = []
    for op in SpacegroupAnalyzer(reference, symprec=1e-6).get_symmetry_operations():
        if not mesh_preserved(op.rotation_matrix, mesh):
            continue
        if reference.lattice.get_distance_and_image(op.operate(reference[i].frac_coords), reference[j].frac_coords)[0] > 1e-6:
            continue
        transformed = op.operate_multi(initial.frac_coords)
        distances = []
        for element in ("Li", "S"):
            sites = [k for k, atom in enumerate(initial) if atom.specie.symbol == element]
            pair = reference.lattice.get_all_distances(transformed[sites], final.frac_coords[sites])
            rows, cols = linear_sum_assignment(pair)
            distances.append(float(pair[rows, cols].max()))
        residuals.append(max(distances))
    if not residuals:
        raise ValueError("No mesh-compatible endpoint transformation")
    return min(residuals)


def main():
    if not __debug__:
        raise RuntimeError("Raw audit requires Python assertions enabled")
    audit, archive, trajectory, evidence = read_source()
    meta = audit["metadata"]
    assert (meta["atoms"], meta["charge_e"], meta["supercell"], meta["kmesh"]) == (80, -1, [3, 3, 3], [3, 3, 3])
    package = ROOT / "deployment/Li2S_size_NEB_V100_v1"
    manifest = json.loads(checked(package / "manifest.json", audit["package_manifest_sha256"]))
    for name, digest in manifest["files"].items():
        checked(package / name, digest)
    inputs = ROOT / "campaigns/diffusion_size_v1" / meta["case"]
    input_manifest = json.loads((inputs / "manifest.json").read_bytes())
    assert input_manifest["metadata"] == meta
    for name, digest in input_manifest["files"].items():
        checked(inputs / name, digest)
    parent_path = ROOT / "results/server_snapshots/Li2S/CONTCAR"
    parent = Structure.from_str(checked(parent_path, meta["parent_CONTCAR_sha256"]).decode(), fmt="poscar")
    reference = Structure.from_file(inputs / "perfect_reference_POSCAR")
    regenerated = parent.copy()
    regenerated.make_supercell(meta["supercell"])
    assert [a.specie.symbol for a in reference] == [a.specie.symbol for a in regenerated]
    assert np.allclose(reference.lattice.matrix, regenerated.lattice.matrix, atol=1e-9, rtol=0)
    assert np.allclose(reference.frac_coords, regenerated.frac_coords, atol=1e-9, rtol=0)
    images = read(io.BytesIO(trajectory), format="traj", index="-7:")
    moving = meta["moving_atom_after_removal"]
    assert len(images) == 7 and all(len(a) == 80 and a[moving].symbol == "Li" for a in images)
    initial, final = [AseAtomsAdaptor.get_structure(image) for image in (images[0], images[-1])]
    vacancies = [identify_vacancy(reference, val) for val in (initial, final)]
    i, j = [row["vacancy_site_in_pristine"] for row in vacancies]
    assert [i, j] == [meta["vacancy_site_in_perfect"], meta["final_vacancy_site_in_perfect"]]
    winding = continuous_atom_path(images, moving)
    ideal_begin, ideal_end = [read(inputs / side / "POSCAR", format="vasp") for side in ("initial", "final")]
    ideal = ideal_end.positions[moving] - ideal_begin.positions[moving]
    first, _ = find_mic(images[0].positions[moving] - ideal_begin.positions[moving], images[0].cell, pbc=True)
    last, _ = find_mic(images[-1].positions[moving] - ideal_end.positions[moving], images[-1].cell, pbc=True)
    error = float(np.linalg.norm(np.array(winding["continuous_net_displacement_A"]) - ideal - last + first))
    assert error < 1e-6 and np.isclose(np.linalg.norm(ideal), meta["hop_distance_A"], rtol=0, atol=1e-6)
    primitive_sites = [k for k, atom in enumerate(parent) if atom.specie.symbol == "Li"]
    source_primitive = parent.lattice.get_fractional_coords(reference[i].coords)
    origin, = [k for k in primitive_sites if parent.lattice.get_distance_and_image(source_primitive, parent[k].frac_coords)[0] < 1e-6]
    orbit = set()
    operations = 0
    vacancy_vector = parent.lattice.get_fractional_coords(-ideal)
    for op in SpacegroupAnalyzer(parent, symprec=1e-6).get_symmetry_operations():
        if mesh_preserved(op.rotation_matrix, meta["kmesh"]):
            permutation, _ = permutation_for(parent, op, 1e-6)
            begin = permutation[origin]
            vector = parent.lattice.get_cartesian_coords(op.rotation_matrix @ vacancy_vector)
            finish, image, _ = destination(parent, primitive_sites, begin, vector)
            orbit.add(canonical(begin, finish, image))
            operations += 1
    assert orbit == directed_shell(parent, primitive_sites, meta["hop_distance_A"])
    graph = periodic_connectivity(primitive_sites, sorted(orbit))
    assert graph["single_connected_lifted_periodic_graph"] and directions(graph) == ["a", "b", "c"]
    best_match = equivalent_endpoints(reference, initial, final, i, j, meta["kmesh"])
    tolerance_sweep = []
    for tol in (1e-6, 1e-5, 1e-4, 1e-3):
        analyzer = SpacegroupAnalyzer(initial, symprec=tol)
        tolerance_sweep.append(dict(tolerance_A=tol, initial_spacegroup=analyzer.get_space_group_number(),
                                    operations=len(analyzer.get_symmetry_operations())))
    rows = [
        dict(begin=a, end=b, image=list(image),
             vacancy_displacement_A=((parent[b].frac_coords + image - parent[a].frac_coords) @ parent.lattice.matrix).tolist())
        for a, b, image in sorted(orbit)
    ]
    result = dict(
        source=evidence, source_checkpoint=archive.relative_to(ROOT).as_posix(),
        path_model=dict(atoms=meta["atoms"], charge_e=meta["charge_e"], kmesh=meta["kmesh"],
                        parent_CONTCAR_sha256=meta["parent_CONTCAR_sha256"], actual_endpoint_vacancies=vacancies,
                        winding=winding, branch_geometry_residual_A=error,
                        CI_fmax_eV_A=audit["reconstructed_CI_fmax_eV_A"]),
        nearest_pristine_neighbor_length_A=meta["hop_distance_A"], primitive_Li_sites=primitive_sites,
        mesh_compatible_operations=operations, nearest_shell_edges=rows, exact_periodic_graph=graph,
        exact_cell_axis_translations=directions(graph), best_defective_endpoint_symmetry_geometry_match_A=best_match,
        defective_initial_tolerance_sweep=tolerance_sweep,
        scope="The single calculated representative is a member of the whole nearest-neighbor geometric orbit. "
              "No energies assigned to expanded edges. Frozen cutoff/k checks do not replace a reoptimized "
              "path or sampling of defects, higher shells, or rotated quantum forces.",
        rotated_actual_quantum_parity_verified=False, size_convergence_verified=False,
        migration_kinetic_network_verified=False, ionic_conductivity_S_cm=None,
    )
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"{len(rows)} primitive-cell edges, full translation lattice, endpoint symmetry residual {best_match:.6g} A")


if __name__ == "__main__":
    main()
