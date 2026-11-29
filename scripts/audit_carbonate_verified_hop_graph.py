"""Bind all three audited carbonate NEBs to the periodic hop graph."""
import io
import json
import sqlite3
import zipfile
from contextlib import closing

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.core import Structure
from sympy import Matrix

from collect_carbonate_NEB_terminal_v1 import ROOT, sha
from crystal_migration_ingest import carbonate_source
from periodic_graph_contract import periodic_connectivity


DB = ROOT/"results/crystal_database_v1/sei_crystal_phases.sqlite"
REQUESTS = ROOT/"results/Li_hop_symmetry_v1/requests.json"
OUT = ROOT/"results/carbonate_verified_hop_graph_v2.json"
JOBS = (194928,194941,194979)
AXES = ("a","b","c")


def review_path(db, index, job, group, parent_reference, requests_sha):
    calculation = f"DFT:NEB:{job}"
    row = db.execute("""SELECT source_audit_path,source_audit_sha256,model_scope_json,
                        provenance_json,single_phase_id FROM calculation_record WHERE id=?""",
                     (calculation,)).fetchone()
    name, digest, scope, provenance, phase = row
    assert phase=="COD:9008283"
    stored = (ROOT/name).read_bytes()
    assert sha(stored)==digest
    audit = json.loads(stored)
    package = ROOT/"deployment"/f"carbonate_class{index}_NEB_GPU_v1"
    verified, archive, prefix = carbonate_source(ROOT,audit,package)
    model = json.loads(scope)["original_model_metadata"]
    assert verified["metadata"]==model and model["parent_archive"]==parent_reference
    assert model["representative"]==group["representative"] and model["source_requests_sha256"]==requests_sha
    assert (model["class_index"],model["atoms"],model["charge_e"],model["NELECT"])==(index,95,-1,446)
    seed = json.loads((package/"audit.json").read_bytes())
    assert seed["metadata"]==model
    controls = json.loads(provenance)["carbonate_frozen_controls_actual_identity_audit"]
    control_bytes = (ROOT/controls["audit"]).read_bytes()
    assert sha(control_bytes)==controls["audit_sha256"]
    raw_controls = json.loads(control_bytes)
    assert raw_controls["all_expected_calls_closed"] and raw_controls["frozen_geometry_energy_sensitivity_accepted"]
    with zipfile.ZipFile(archive) as raw:
        trajectory = raw.read(prefix+"climb.traj")
    assert sha(trajectory)==audit["climb_trajectory_sha256"]
    images = read(io.BytesIO(trajectory),index="-7:",format="traj")
    assert len(images)==7 and all(len(a)==95 for a in images)
    moving = seed["moving_atom_index"]
    assert all(a[moving].symbol=="Li" for a in images)
    cell = images[0].cell
    coords = np.array([a.positions[moving] for a in images])
    jumps, _ = find_mic(np.diff(coords,axis=0),cell,pbc=True)
    assert np.linalg.norm(jumps,axis=1).max()<1.5
    summed = jumps.sum(axis=0)
    expected = np.array(seed["moving_atom_MIC_displacement_A"])
    offset = np.linalg.solve(cell.array.T,summed-expected)
    winding = np.rint(offset).astype(int)
    assert not winding.any() and np.linalg.norm(summed-expected)<1e-5
    displacement = -np.asarray(group["representative"]["displacement_A"])
    assert np.isclose(np.linalg.norm(summed-displacement),seed["moving_direction_difference_from_pristine_hop_A"],atol=1e-6)
    direction = summed/np.linalg.norm(summed)
    progress = np.r_[0.,np.cumsum(jumps@direction)]
    assert np.all(np.diff(progress)>0)
    expected_energies = {key:float(json.loads(value)) for key,value in db.execute(
        "SELECT quantity,value_json FROM property_observation WHERE calculation_id=? AND quantity LIKE '%barrier_eV'",(calculation,))}
    assert abs(expected_energies["forward_path_barrier_eV"]-audit["forward_barrier_eV"])<1e-9
    assert abs(expected_energies["reverse_path_barrier_eV"]-audit["reverse_barrier_eV"])<1e-9
    return dict(class_index=index,calculation_id=calculation,source_job=job,raw_audit_path=name,raw_audit_sha256=digest,
                trajectory_sha256=sha(trajectory),frozen_controls=controls,
                moving_atom_index=moving,actual_unwrapped_Li_displacement_A=summed.tolist(),
                projected_progress_A=progress.tolist(),supercell_winding_relative_to_declared_branch=winding.tolist(),
                max_forward_reverse_barrier_eV=max(expected_energies.values()),specified_path_barriers=expected_energies)


def directions(graph):
    indices=set()
    for component in graph["components"]:
        columns = component["translation_subgroup_HNF_columns"]
        if not columns:
            continue
        basis = Matrix(columns).T
        for j in range(3):
            target = Matrix([int(i==j) for i in range(3)])
            try:
                vector, _ = basis.gauss_jordan_solve(target)
            except ValueError:
                continue
            if all(v.is_Integer for v in vector):
                indices.add(AXES[j])
    return sorted(indices)


def main():
    requests_bytes = REQUESTS.read_bytes()
    requests_sha = sha(requests_bytes)
    graph = next(x for x in json.loads(requests_bytes)["phases"] if x["phase"]=="Li2CO3")
    manifest = ROOT/"campaigns/remaining_transport_classes_v1/manifest.json"
    cases = sorted((x for x in json.loads(manifest.read_bytes())["cases"] if x["phase"]=="Li2CO3"),
                   key=lambda x:x["class_index"])
    assert len(cases)==len(graph["classes"])==3
    source = cases[0]["parent_archive"]
    archive = ROOT/"results/server_bundles"/source["file"]
    assert archive.stat().st_size==source["bytes"] and sha(archive.read_bytes())==source["sha256"]
    with zipfile.ZipFile(archive) as z:
        cell = z.read("campaigns/bulk_pilot_v1/Li2CO3/relax/CONTCAR")
    assert sha(cell)==graph["source_CONTCAR_sha256"]
    structure = Structure.from_str(cell.decode(),fmt="poscar")
    sites = [i for i,s in enumerate(structure) if s.specie.symbol=="Li"]
    edges, paths = {}, []
    with closing(sqlite3.connect(DB.resolve().as_uri()+"?mode=ro",uri=True)) as db:
        for i,(case,group,job) in enumerate(zip(cases,graph["classes"],JOBS,strict=True)):
            assert case["class_index"]==i and case["source_requests_sha256"]==requests_sha
            assert case["representative"]==group["representative"] and case["parent_archive"]==source
            edges[i]=[]
            for member in group["members"]:
                begin,end,shift = (member[k] for k in ("initial_primitive_site","final_primitive_site","image"))
                length = np.linalg.norm((structure[end].frac_coords+shift-structure[begin].frac_coords)@structure.lattice.matrix)
                assert begin in sites and end in sites and abs(length-member["distance_A"])<1e-6
                edges[i].append((begin,end,shift))
            paths.append(review_path(db,i,job,group,source,requests_sha))
    active=[]
    levels=[]
    for path in sorted(paths,key=lambda p:p["max_forward_reverse_barrier_eV"]):
        active.append(path["class_index"])
        proof=periodic_connectivity(sites,[e for i in active for e in edges[i]])
        levels.append(dict(barrier_cutoff_eV=path["max_forward_reverse_barrier_eV"],classes=active.copy(),
                           exact_primitive_axis_translations_present=directions(proof),graph=proof))
    assert not any(x["graph"]["single_connected_lifted_periodic_graph"] for x in levels[:-1])
    assert levels[-1]["graph"]["single_connected_lifted_periodic_graph"]
    report=dict(source_requests_sha256=requests_sha,source_parent_CONTCAR_sha256=sha(cell),
                source_parent_archive_sha256=source["sha256"],crystal_db_sha256=sha(DB.read_bytes()),
                representatives=paths,geometric_connectivity_at_barrier_cutoffs=levels,
                lowest_sampled_class_cutoff_for_connected_geometry_eV=levels[-1]["barrier_cutoff_eV"],
                complete_kinetic_network_verified=False,ionic_conductivity_S_cm=None,
                scope="Connectivity of the first three geometric symmetry classes on the original parent. "
                      "Each class has one verified path; equivalent members are expanded geometrically. "
                      "Missing longer hops, size convergence, rate prefactors and defect populations "
                      "preclude an experimental activation energy or absolute conductivity.")
    OUT.write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps([{k:v for k,v in item.items() if k!="graph"} for item in levels]))


if __name__=="__main__":
    main()
