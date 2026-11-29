"""Reconstruct the historical matched-cell rigid cleavage curves from raw DFT."""
import io
import json
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.vasp import Incar

from analyze_rigid_cleavage import EV_A2_TO_J_M2
from crystal_property_ingest import encode, sha
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import paw_signature
from queue_dedicated_DFT_parity import charge_and_result

PHASES = {"LiF": ("COD:9008667", [1, 0, 0], [0, 4, 6], {"Li": 1, "F": -1}),
          "Li2S": ("COD:9009060", [1, 1, 0], [0, 4, 6, 8, 10], {"Li": 1, "S": -2})}


def read_point(directory, entry, point):
    path = directory / entry["file"]
    if path.stat().st_size != entry["bytes"] or sha(path.read_bytes()) != entry["sha256"]:
        raise ValueError("Historical cleavage archive differs")
    prefix = "campaigns/" + entry.get("campaign", "cleavage_pilot_v1") + "/" + entry["phase"] + "/"
    leaf = prefix + "static/"
    with zipfile.ZipFile(path) as z, tempfile.TemporaryDirectory() as tmp:
        result = json.loads(z.read(prefix + "result.json"))
        metadata = json.loads(z.read(prefix + "metadata.json"))
        if metadata != result["metadata"] or metadata["separation_A"] != point["separation_A"]:
            raise ValueError("Actual cleavage metadata differs")
        inc, kpoints, poscar, xml = [z.read(leaf + n) for n in ("INCAR", "KPOINTS", "POSCAR", "vasprun.xml")]
        if sha(xml) != point["XML_sha256"]:
            raise ValueError("Actual cleavage XML differs")
        if any(z.read(prefix + name) != raw for name, raw in (("INCAR", inc), ("KPOINTS", kpoints), ("POSCAR", poscar))):
            raise ValueError("Executed cleavage inputs changed")
        if b"General timing and accounting" not in z.read(leaf + "OUTCAR"):
            raise ValueError("Cleavage SCF termination evidence missing")
        backend = "historical_backend_unidentified"
        if leaf + "mpi_allocation.json" in z.namelist():
            backend = "recorded_historical_MPI"
        if leaf + "GPU_backend.json" in z.namelist():
            if b"OpenACC runtime initialized" not in z.read(leaf + "vasp.stdout"):
                raise ValueError("Recorded GPU run lacks runtime evidence")
            backend = "recorded_historical_GPU"
        folder = Path(tmp)
        (folder / "vasprun.xml").write_bytes(xml)
        actual = charge_and_result(folder)
        atoms = read(folder / "vasprun.xml", format="vasp-xml")
        seed = read(io.StringIO(poscar.decode()), format="vasp")
    tree = ET.fromstring(xml)
    params = tree.find("parameters")
    if len(tree.findall("calculation")) != 1 or actual["charge_e"] != 0 or len(atoms) != metadata["atoms"]:
        raise ValueError("Expected one closed neutral slab static")
    if abs(actual["energy_eV"] - result["energy_eV"]) > 1e-7:
        raise ValueError("Reported cleavage energy differs from XML")
    incar = Incar.from_str(inc.decode())
    for k, expected in dict(IBRION=-1, NSW=0, ISPIN=1, ENMAX=incar["ENCUT"]).items():
        if float(params.find(f".//i[@name='{k}']").text) != expected:
            raise ValueError(f"Runtime cleavage parameter {k} differs")
    if params.find(".//i[@name='GGA']").text.strip().upper() != "PE":
        raise ValueError("Cleavage calculation is not scalar PBE")
    for k in ("LHFCALC", "LSORBIT", "LNONCOLLINEAR", "LDAU"):
        if params.find(f".//i[@name='{k}']").text.strip().upper() not in {"F", "FALSE", ".FALSE."}:
            raise ValueError(f"Unexpected cleavage parameter {k}")
    mesh = list(map(int, tree.find("kpoints/generation/v[@name='divisions']").text.split()))
    if mesh != metadata["kmesh"] or mesh != list(unshifted_gamma_mesh(kpoints.decode())):
        raise ValueError("Cleavage k mesh differs")
    if atoms.get_chemical_symbols() != seed.get_chemical_symbols() or not np.allclose(atoms.cell, seed.cell, atol=1e-7, rtol=0):
        raise ValueError("Cleavage input/output cell or species mismatch")
    if max(find_mic(atoms.positions - seed.positions, atoms.cell, pbc=True)[1]) > 1e-6:
        raise ValueError("Cleavage sites moved in the rigid calculation")
    evidence = dict(separation_A=point["separation_A"], source_archive=entry, XML_sha256=sha(xml),
                    INCAR_sha256=sha(inc), KPOINTS_sha256=sha(kpoints), POSCAR_sha256=sha(poscar),
                    energy_eV=actual["energy_eV"], metadata=metadata, actual_XML_PAW_signature=paw_signature(xml),
                    actual_kmesh=mesh, actual_INCAR=dict(incar), historical_backend=backend,
                    geometry=AseAtomsAdaptor.get_structure(atoms).as_dict())
    return atoms, evidence


def audit(root):
    directory = root / "results/server_bundles"
    frozen_catalog = directory / "manifest_20261105T010041Z.json"
    catalog = {r["file"]: r for r in json.loads(frozen_catalog.read_bytes())["archives"]}
    summary = json.loads((root / "results/rigid_cleavage_summary.json").read_bytes())
    rows = []
    for row in summary["materials"]:
        phase = row["phase"]
        phase_id, hkl, gaps, formal = PHASES[phase]
        if row["hkl"] != hkl or [p["separation_A"] for p in row["points"]] != gaps:
            raise ValueError("Unexpected rigid cleavage series")
        points = []
        reference_split = None
        for point in row["points"]:
            atoms, data = read_point(directory, catalog[point["source_archive"]], point)
            gap = point["separation_A"]
            if not gap:
                intact, zero = atoms, data
                normal = np.cross(*intact.cell.array[:2])
                area = np.linalg.norm(normal)
                normal /= area
            if (not np.allclose(atoms.cell, intact.cell, atol=1e-7, rtol=0)
                or atoms.get_chemical_symbols() != intact.get_chemical_symbols()
                or any(data[k] != zero[k] for k in ("INCAR_sha256", "KPOINTS_sha256", "actual_XML_PAW_signature"))
                or data["metadata"]["hkl"] != hkl
                or abs(data["metadata"]["area_A2"] - area) > 1e-6):
                raise ValueError("Rigid cleavage comparison changed cell, plane or numerical method")
            if gap:
                displacement = find_mic(atoms.positions - intact.positions, intact.cell, pbc=True)[0]
                signed = displacement @ normal
                lower = signed < 0
                if reference_split is None:
                    reference_split = lower
                elif not np.array_equal(lower, reference_split):
                    raise ValueError("Cleavage half membership changed across gaps")
                if not np.allclose(abs(signed), gap / 2, atol=1e-6, rtol=0):
                    raise ValueError("Actual displacement does not open the specified gap")
                if np.max(abs(displacement - signed[:, None] * normal)) > 1e-6:
                    raise ValueError("Rigid halves translated tangentially")
                z = intact.positions @ normal
                if max(z[lower]) >= min(z[~lower]):
                    raise ValueError("Actual translations do not define a single cleavage plane")
                for mask, key in ((lower, "lower_atoms"), (~lower, "upper_atoms")):
                    counts = Counter(np.array(atoms.get_chemical_symbols())[mask])
                    if sum(counts.values()) != data["metadata"][key] or sum(formal[e] * n for e, n in counts.items()) != 0:
                        raise ValueError("Incorrect neutral half composition")
            energy = data["energy_eV"] - zero["energy_eV"]
            work = energy / area * EV_A2_TO_J_M2
            if not np.isfinite(work) or abs(work - point["work_of_separation_J_m2"]) > 1e-6:
                raise ValueError("Raw rigid cleavage work differs from prior summary")
            external_vacuum = abs(atoms.cell.array[2] @ normal) - np.ptp(atoms.positions @ normal)
            if abs(external_vacuum - data["metadata"]["minimum_external_vacuum_A"]) > 1e-6:
                raise ValueError("Recorded external vacuum differs from actual geometry")
            data.update(work_J_m2=work, energy_difference_eV=energy, actual_external_vacuum_A=external_vacuum)
            points.append(data)
        rows.append(dict(phase=phase, phase_id=phase_id, hkl=hkl, actual_area_A2=area, points=points))
    if {r["phase"] for r in rows} != set(PHASES) or len(rows) != len(PHASES):
        raise ValueError("Missing rigid cleavage series")
    return rows


def ingest_rigid_cleavage(connection, root):
    rows = audit(root)
    report = root / "results/crystal_database_v1/rigid_cleavage_raw_audit.json"
    report.write_text(encode({"materials": rows}) + "\n", encoding="utf-8")
    relative = report.relative_to(root).as_posix()
    digest = sha(report.read_bytes())
    imported = []
    for row in rows:
        phase = row["phase"]
        calc = "DFT_DERIVED:rigid_cleavage:" + phase + ":" + "".join(map(str, row["hkl"]))
        scope = dict(phase=phase, hkl=row["hkl"], actual_area_A2=row["actual_area_A2"],
                     rigid_finite_slab=True, surface_relaxation=False, slab_thickness_converged=False,
                     fracture_toughness_assigned=False, multiobjective_ranking_admitted=False)
        method = dict(functional="PBE", energy_definition="(E0 separated - E0 intact)/one cleavage plane area",
                      new_DFT_performed=False)
        connection.execute("INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)",
                           (calc, row["phase_id"], "rigid_slab_work_of_separation", encode(method), encode(scope),
                            relative, digest, encode({"source_audit": relative, "intact_XML_sha256": row["points"][0]["XML_sha256"]})))
        for p in row["points"]:
            geometry = calc + ":gap_" + str(p["separation_A"])
            connection.execute("INSERT INTO calculation_geometry VALUES(?,?,?,?,?)",
                               (geometry, calc, "rigid_slab_at_prescribed_gap", p["XML_sha256"], encode(p["geometry"])))
            connection.execute("INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)",
                               (geometry + ":work", calc, geometry, "rigid_work_of_separation_J_m2", encode(p["work_J_m2"]),
                                "J/m^2", "matched_finite_rigid_slab_energy_difference", encode(dict(scope, gap_A=p["separation_A"])), 0))
        imported.append(dict(calculation_id=calc, phase=phase, observations=len(row["points"]), source_audit=relative))
    return imported
