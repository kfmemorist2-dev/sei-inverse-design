"""Replay the closed SG31 path and audit geometric coverage in both phosphate cells."""

import io
import json
import sqlite3
import zipfile
from contextlib import closing
from itertools import combinations

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.core import Structure

from audit_carbonate_verified_hop_graph import DB, ROOT, directions, sha
from crystal_migration_ingest import carbonate_source, require_complete_controls
from periodic_graph_contract import periodic_connectivity

SG31_JOB = 195884
OUT = ROOT / "results/phosphate_polymorph_hop_coverage_v1.json"


def checked_bytes(path, digest):
    payload = path.read_bytes()
    if sha(payload) != digest:
        raise ValueError(f"Hash mismatch: {path}")
    return payload


def archived_parent(reference, member, digest):
    archive = ROOT / "results/server_bundles" / reference["file"]
    if archive.stat().st_size != reference["bytes"]:
        raise ValueError(f"Archive size mismatch: {archive}")
    with zipfile.ZipFile(io.BytesIO(checked_bytes(archive, reference["sha256"]))) as raw:
        cell = raw.read(member)
    if sha(cell) != digest:
        raise ValueError(f"Unexpected parent structure: {member}")
    return Structure.from_str(cell.decode(), fmt="poscar")


def checked_edges(structure, request, site_label):
    sites = [index for index, atom in enumerate(structure) if atom.specie.symbol == "Li"]
    if request.get("Li_sites", sites) != sites:
        raise ValueError("Li site index list disagrees with archived parent")
    edges_by_class = {}
    undirected_keys = set()
    for index, group in enumerate(request["classes"]):
        members = group["members"]
        if len(members) != group["multiplicity"] or group["representative"] not in members:
            raise ValueError(f"Class {index} multiplicity or representative mismatch")
        edges_by_class[index] = []
        for member in members:
            begin = member[f"initial_{site_label}_site"]
            end = member[f"final_{site_label}_site"]
            shift = tuple(member["image"])
            key = min((begin, end, shift), (end, begin, tuple(-x for x in shift)))
            if begin not in sites or end not in sites or key in undirected_keys:
                raise ValueError(f"Invalid or duplicated hop in class {index}: {member}")
            displacement = (
                structure[end].frac_coords + shift - structure[begin].frac_coords
            ) @ structure.lattice.matrix
            if not np.allclose(displacement, member["displacement_A"], atol=1e-6, rtol=0):
                raise ValueError(f"Hop displacement disagrees with archived parent: {member}")
            if not np.isclose(np.linalg.norm(displacement), member["distance_A"], atol=1e-6, rtol=0):
                raise ValueError(f"Hop length disagrees with archived parent: {member}")
            undirected_keys.add(key)
            edges_by_class[index].append((begin, end, shift))
    if len(undirected_keys) != request["geometric_edges"]:
        raise ValueError("Incomplete geometric edge list")
    return sites, edges_by_class


def verified_sg31_path(group, reference, requests_sha):
    calculation = f"DFT:NEB:{SG31_JOB}"
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as db:
        row = db.execute(
            """SELECT single_phase_id, source_audit_path, source_audit_sha256,
                      model_scope_json, provenance_json
               FROM calculation_record WHERE id = ?""", (calculation,),
        ).fetchone()
        barriers = {key: json.loads(value) for key, value in db.execute(
            """SELECT quantity, value_json FROM property_observation
               WHERE calculation_id = ? AND quantity LIKE '%path_barrier_eV'""", (calculation,),
        )}
    phase, audit_file, audit_sha, scope, provenance = row
    audit = json.loads(checked_bytes(ROOT / audit_file, audit_sha))
    package = ROOT / "deployment/phosphate_class0_NEB_GPU_v1"
    normalized, archive, prefix = carbonate_source(ROOT, audit, package)
    model = json.loads(scope)["original_model_metadata"]
    seed = json.loads((package / "audit.json").read_bytes())
    if (
        phase != "COD:9012500"
        or seed["metadata"] != model or normalized["metadata"] != model
        or model["representative"] != group["representative"]
        or model["parent_archive"] != reference or model["source_requests_sha256"] != requests_sha
        or (model["class_index"], model["atoms"], model["charge_e"], model["NELECT"]) != (0, 127, -1, 606)
    ):
        raise ValueError("Closed path does not match the SG31 class-0 charged-vacancy model")
    controls = json.loads(provenance)["carbonate_frozen_controls_actual_identity_audit"]
    require_complete_controls(json.loads(checked_bytes(ROOT / controls["audit"], controls["audit_sha256"])))
    with zipfile.ZipFile(archive) as raw:
        trajectory = raw.read(prefix + "climb.traj")
    if sha(trajectory) != audit["climb_trajectory_sha256"]:
        raise ValueError("Archived climbing trajectory differs from terminal audit")
    images = read(io.BytesIO(trajectory), index="-7:", format="traj")
    moving = seed["moving_atom_index"]
    cell = images[0].cell
    if len(images) != 7 or any(
        len(image) != 127 or image[moving].symbol != "Li"
        or not np.allclose(image.cell, cell, atol=1e-8, rtol=0)
        for image in images
    ):
        raise ValueError("Unexpected archived climbing-image geometry")
    jumps, lengths = find_mic(np.diff([image.positions[moving] for image in images], axis=0), cell, pbc=True)
    summed = jumps.sum(axis=0)
    expected = np.asarray(seed["moving_atom_MIC_displacement_A"])
    vacancy_vector = np.asarray(group["representative"]["displacement_A"])
    if not np.allclose(summed, expected, atol=1e-5, rtol=0) or not np.isclose(
        np.linalg.norm(summed + vacancy_vector),
        seed["moving_direction_difference_from_pristine_hop_A"], atol=1e-6, rtol=0,
    ):
        raise ValueError("Archived Li winding differs from the declared vacancy branch")
    for side in ("forward", "reverse"):
        if not np.isclose(barriers[f"{side}_path_barrier_eV"], audit[f"{side}_barrier_eV"], atol=1e-9, rtol=0):
            raise ValueError("Typed barrier does not match replayed raw path")
    return dict(
        class_index=0, calculation_id=calculation, phase_id=phase, source_job=SG31_JOB,
        raw_audit_path=audit_file, raw_audit_sha256=audit_sha, frozen_controls=controls,
        trajectory_sha256=sha(trajectory), CI_fmax_eV_A=audit["CI_fmax_eV_A"],
        moving_atom_index=moving, Li_image_hop_lengths_A=lengths.tolist(),
        actual_unwrapped_Li_displacement_A=summed.tolist(), specified_path_barriers_eV=barriers,
    )


def coverage(sites, edges_by_class, sampled):
    proofs = {}
    for size in range(len(edges_by_class) + 1):
        for subset in combinations(edges_by_class, size):
            graph = periodic_connectivity(sites, [edge for index in subset for edge in edges_by_class[index]])
            proofs[subset] = graph
    connected = [subset for subset, graph in proofs.items() if graph["single_connected_lifted_periodic_graph"]]
    if not connected:
        raise ValueError("The full reviewed geometry does not form a single periodic lift")
    minimum = [subset for subset in connected if len(subset) == len(connected[0])]
    additions = [
        tuple(index for index in subset if index not in sampled)
        for subset in connected if set(sampled).issubset(subset)
    ]
    shortest_additions = [subset for subset in additions if len(subset) == min(map(len, additions))]
    return dict(
        all_subset_summaries=[
            dict(classes=subset, component_ranks=[c["periodic_translation_rank"] for c in graph["components"]],
                 exact_cell_axis_translations=directions(graph),
                 single_connected_lifted_periodic_graph=graph["single_connected_lifted_periodic_graph"])
            for subset, graph in proofs.items()
        ],
        smallest_connected_class_sets=minimum,
        smallest_additions_if_sampled_classes_retained=shortest_additions,
        required_across_smallest_additions=sorted(set.intersection(*(set(row) for row in shortest_additions))),
        sampled_class_geometry=proofs[sampled],
        smallest_connected_class_set_proofs=[dict(classes=subset, graph=proofs[subset]) for subset in minimum],
    )


def sg31_endpoint_evidence(cases):
    inventory_path = ROOT / "results/remaining_transport_coverage_audit_v1.json"
    inventory = json.loads(inventory_path.read_bytes())
    audit_path = ROOT / inventory["raw_endpoint_audit"]
    audit = json.loads(checked_bytes(audit_path, inventory["raw_endpoint_audit_sha256"]))
    results = []
    verified_archives = set()
    for case in cases:
        endpoints = {}
        for side in ("initial", "final"):
            row, = (
                record for record in audit["closed_endpoints"]
                if record["case"] == case["case"] and record["endpoint"] == side
            )
            if not row["endpoint_accepted"] or (row["charge_e"], row["NELECT"]) != (-1, 606):
                raise ValueError(f"Unaccepted or incompatible endpoint: {case['case']} {side}")
            reference = row["raw_archive"]
            archive = ROOT / "results/server_bundles" / reference["file"]
            if archive not in verified_archives:
                with zipfile.ZipFile(io.BytesIO(checked_bytes(archive, reference["sha256"]))) as raw:
                    for member, key in (("vasprun.xml", "XML_sha256"), ("CONTCAR", "CONTCAR_sha256")):
                        if sha(raw.read(f"{row['source_directory']}/{member}")) != row[key]:
                            raise ValueError(f"Endpoint archive member differs from raw audit: {archive} {member}")
                verified_archives.add(archive)
            force = row["max_force_eV_A"]
            gate = row["strict_endpoint_force_005_passed"]
            if gate != (force <= 0.005):
                raise ValueError("Inconsistent endpoint residual-force gate")
            endpoints[side] = dict(
                max_force_eV_A=force, force_gate_0p005_passed=gate, raw_archive=reference,
                source_directory=row["source_directory"], XML_sha256=row["XML_sha256"],
                CONTCAR_sha256=row["CONTCAR_sha256"],
                reused_exact_canonical_output=row.get("reused_exact_canonical_output", False),
            )
        results.append(dict(class_index=case["class_index"], endpoints=endpoints))
    return dict(
        source_audit_path=audit_path.relative_to(ROOT).as_posix(),
        source_audit_sha256=inventory["raw_endpoint_audit_sha256"],
        scope="Archived endpoint screening geometries; the 0.005 eV/A endpoint gate is evaluated independently "
              "from the closed class-0 CI-NEB acceptance.",
        classes=results,
    )


def main():
    manifest = ROOT / "campaigns/remaining_transport_classes_v1/manifest.json"
    cases = sorted(
        (case for case in json.loads(manifest.read_bytes())["cases"] if case["phase"] == "Li3PO4"),
        key=lambda row: row["class_index"],
    )
    results = {}
    for key, name, path, label, parent_member in (
        ("SG31", "Li3PO4", "Li_hop_symmetry_v1", "primitive",
         "campaigns/bulk_pilot_v1/Li3PO4/relax/CONTCAR"),
        ("gamma_Pnma", "gamma_Li3PO4", "polymorph_Li_hop_requests_v1", "parent",
         "campaigns/polymorph_relax_continuation_v1/gamma_Li3PO4/job_194844/relax2/CONTCAR"),
    ):
        requests = ROOT / "results" / path / "requests.json"
        payload = requests.read_bytes()
        request = next(row for row in json.loads(payload)["phases"] if row["phase"] == name)
        digest = sha(payload)
        if key == "SG31":
            reference = cases[0]["parent_archive"]
            parent_sha = request["source_CONTCAR_sha256"]
            for index, (case, group) in enumerate(zip(cases, request["classes"], strict=True)):
                if (
                    case["class_index"] != index or case["representative"] != group["representative"]
                    or case["parent_archive"] != reference or case["source_requests_sha256"] != digest
                ):
                    raise ValueError("SG31 geometry request differs from the campaign manifest")
        else:
            if request["space_group"] != 62 or not request["strict_parent_geometry_accepted"]:
                raise ValueError("Reviewed γ parent must be strictly relaxed Pnma")
            checked_bytes(ROOT / request["parent_audit"], request["parent_audit_sha256"])
            reference = request["source_archive"]
            parent_sha = request["parent_CONTCAR_sha256"]
        structure = archived_parent(reference, parent_member, parent_sha)
        sites, edges = checked_edges(structure, request, label)
        sampled = [verified_sg31_path(request["classes"][0], reference, digest)] if key == "SG31" else []
        results[key] = dict(
            phase=name, request_file=str(requests.relative_to(ROOT).as_posix()), request_sha256=digest,
            parent_archive=reference, parent_member=parent_member, parent_CONTCAR_sha256=parent_sha,
            Li_sites=sites, geometric_edge_count=sum(map(len, edges.values())),
            representatives=[group["representative"] for group in request["classes"]],
            verified_DFT_representatives=sampled, periodic_geometry=coverage(
                sites, edges, tuple(row["class_index"] for row in sampled)
            ),
            kinetic_network_verified=False, ionic_conductivity_S_cm=None,
        )
    OUT.write_text(json.dumps(dict(
        scope="Exact periodic geometry within the two reviewed pristine-cell request sets. "
              "SG31 class 0 has one verified representative; symmetry-related defective kinetics "
              "and all gamma barriers in this review remain unverified.",
        phases=results,
        SG31_archived_screening_endpoints=sg31_endpoint_evidence(cases),
    ), indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
