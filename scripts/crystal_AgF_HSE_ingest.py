"""Materialize independently re-read historical AgF HSE06 sampled band edges."""
import io
import json
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar

from crystal_electronic_ingest import checked_sampled_edges
from crystal_property_ingest import encode, sha
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import paw_signature, require_normal_gpu_termination, require_same_paw
from queue_dedicated_DFT_parity import charge_and_result
from recorded_input_encoding_contract import require_recorded_LF_input

JOB = "AgF_HSE_static_probe_P40_v1_20261105"
PACKAGE = "AgF_HSE_static_GPU_probe_v1"


def audit(root):
    checkpoint = root / "results/dedicated_checkpoints/20261105T145612Z"
    descriptor = json.loads((checkpoint / "manifest.json").read_bytes())
    receipt = next(row for row in descriptor["checkpoints"] if row["job"] == JOB)
    archive = checkpoint / receipt["local_file"]
    if (receipt["licensed_PAW_or_binaries_included"] or receipt["host_kind"] != "p40"
        or archive.stat().st_size != receipt["bytes"] or sha(archive.read_bytes()) != receipt["sha256"]):
        raise ValueError("Historical HSE checkpoint identity differs")
    package = root / "deployment" / PACKAGE
    manifest_path = package / "manifest.json"
    manifest = json.loads(manifest_path.read_bytes())
    parent_archive = root / "results/server_bundles/AgF_20261106T034130Z.zip"
    with zipfile.ZipFile(parent_archive) as source:
        prefix = "campaigns/bulk_pilot_v1/AgF/relax/"
        parent_raw = source.read(prefix + "CONTCAR")
        signature = paw_signature(source.read(prefix + "vasprun.xml"))
    parent = Structure.from_str(parent_raw.decode(), fmt="poscar")
    expected_cases = {"AgF_k4_c950": (4, 950), "AgF_k6_c950": (6, 950), "AgF_k6_c1050": (6, 1050)}
    rows = []
    with zipfile.ZipFile(archive) as z:
        prefix = f"queue/{JOB}/"
        provenance = json.loads(z.read(prefix + "provenance.json"))
        summary = json.loads(z.read(prefix + "partial_result.json"))
        prior_audit = json.loads((root / "results/HSE_GPU_static_audits/20261105T150027Z/analysis.json").read_bytes())
        previous = {r["case"]: r for r in prior_audit["closed_cases"]}
        if provenance["package"] != manifest or set(previous) != set(expected_cases):
            raise ValueError("Archived HSE execution package or audit cases differ")
        if len(summary["results"]) != 3 or {r["endpoint"] for r in summary["results"]} != set(expected_cases):
            raise ValueError("Historical HSE comparison set incomplete")
        for row in summary["results"]:
            case = row["endpoint"]
            original = next(r for r in manifest["records"] if r["endpoint"] == case)
            if original["reference_CPU_result"]["structure_sha256"] != sha(parent_raw):
                raise ValueError("Historical HSE case is not tied to the actual PBE parent")
            mesh, cut = expected_cases[case]
            member = prefix + case + "_raw.zip"
            with zipfile.ZipFile(io.BytesIO(z.read(member))) as raw, tempfile.TemporaryDirectory() as tmp:
                folder = Path(tmp)
                encoding = json.loads(raw.read("input_text_encoding.json"))
                for name in ("POSCAR", "INCAR", "KPOINTS"):
                    expected = (package / case / name).read_bytes()
                    actual = raw.read(name)
                    require_recorded_LF_input(name, expected, actual, manifest["files"][case + "/" + name], encoding)
                    (folder / name).write_bytes(actual)
                xml = raw.read("vasprun.xml")
                if sha(xml) != row["XML_sha256"] or sha(xml) != previous[case]["XML_sha256"]:
                    raise ValueError("Archived HSE XML differs")
                require_normal_gpu_termination(raw.read("OUTCAR"), raw.read("vasp.stdout"))
                require_same_paw(xml, signature)
                (folder / "vasprun.xml").write_bytes(xml)
                tree = ET.fromstring(xml)
                quantum = charge_and_result(folder)
                if quantum["NELECT"] != 18 or quantum["charge_e"] != 0 or len(tree.findall("calculation")) != 1:
                    raise ValueError("Actual HSE model is not neutral two-atom static AgF")
                params = tree.find("parameters")
                for k, value in dict(ENMAX=cut, IBRION=-1, NSW=0, ISIF=2, EDIFF=1e-7).items():
                    if float(params.find(f".//i[@name='{k}']").text) != value:
                        raise ValueError(f"Historical HSE runtime {k} differs")
                if params.find(".//i[@name='LDAU']").text.strip().upper() not in {"F", "FALSE", ".FALSE."}:
                    raise ValueError("Unexpected Hubbard correction")
                actual_mesh = list(map(int, tree.find("kpoints/generation/v[@name='divisions']").text.split()))
                if actual_mesh != [mesh] * 3 or list(unshifted_gamma_mesh((folder / "KPOINTS").read_text())) != actual_mesh:
                    raise ValueError("Actual HSE k mesh differs")
                for atoms in (read(folder / "POSCAR", format="vasp"), read(folder / "vasprun.xml", format="vasp-xml")):
                    if atoms.get_chemical_symbols() != ["Ag", "F"] or not np.allclose(atoms.cell.array, parent.lattice.matrix, atol=1e-7, rtol=0):
                        raise ValueError("HSE static cell or species differs")
                    if max(find_mic(atoms.positions - parent.cart_coords, atoms.cell, pbc=True)[1]) > 1e-6:
                        raise ValueError("HSE static sites differ from the actual PBE parent")
                edges = checked_sampled_edges(tree, hse06=True)
                if abs(edges["integer_filling_indirect_gap_eV"] - previous[case]["sampled_gap_eV"]) > 1e-10:
                    raise ValueError("Prior HSE sampled gap differs from raw replay")
                rows.append(dict(case=case, kmesh=actual_mesh, ENCUT_eV=cut, edges=edges,
                                 actual_INCAR=dict(Incar.from_file(folder / "INCAR")), XML_sha256=sha(xml),
                                 inner_archive=member, input_POSCAR_sha256=sha(raw.read("POSCAR")),
                                 normal_OpenACC_runtime_verified=True,
                                 Fock_GPU_execution_profiled_in_this_run=False))
    return dict(source_checkpoint=receipt, checkpoint_path=archive.relative_to(root).as_posix(),
                package_manifest_sha256=sha(manifest_path.read_bytes()), parent_archive=parent_archive.relative_to(root).as_posix(),
                parent_archive_sha256=sha(parent_archive.read_bytes()), parent_CONTCAR_sha256=sha(parent_raw),
                parent_structure=parent.as_dict(), actual_XML_PAW_signature=signature, observations=rows)


def ingest_AgF_HSE_sampled_edges(connection, root):
    audit_result = audit(root)
    report = root / "results/crystal_database_v1/AgF_HSE_sampled_edges_raw_audit.json"
    report.write_text(encode(audit_result) + "\n", encoding="utf-8")
    relative = report.relative_to(root).as_posix()
    digest = sha(report.read_bytes())
    scope = dict(phase="AgF", fixed_PBE_parent=True, HSE06_relaxed_geometry=False, SOC=False,
                 full_BZ_gap_verified=False, electronic_insulation_verified=False,
                 electronic_conductivity_assigned=False, multiobjective_ranking_admitted=False,
                 nontrivial_HSE_force_certified=False, new_DFT_performed=False)
    imports = []
    for row in audit_result["observations"]:
        calc = f"DFT:HSE06:{JOB}:{row['case']}"
        geometry = calc + ":fixed_PBE_geometry"
        method = dict(functional="HSE06", actual_INCAR=row["actual_INCAR"], ENCUT_eV=row["ENCUT_eV"],
                      kmesh=row["kmesh"], actual_XML_PAW_signature=audit_result["actual_XML_PAW_signature"])
        provenance = dict(checkpoint=audit_result["source_checkpoint"], raw_archive_member=row["inner_archive"],
                          raw_XML_sha256=row["XML_sha256"], parent_CONTCAR_sha256=audit_result["parent_CONTCAR_sha256"])
        connection.execute("INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)",
                           (calc, "COD:9008598", "fixed_geometry_HSE06_sampled_electronic", encode(method),
                            encode(scope), relative, digest, encode(provenance)))
        connection.execute("INSERT INTO calculation_geometry VALUES(?,?,?,?,?)",
                           (geometry, calc, "actual_fixed_PBE_geometry", row["input_POSCAR_sha256"], encode(audit_result["parent_structure"])))
        for key in ("VBM_eV", "CBM_eV", "integer_filling_indirect_gap_eV"):
            connection.execute("INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)",
                               (calc + ":" + key, calc, geometry, key, encode(row["edges"][key]), "eV",
                                "sampled_HSE06_eigenvalues_on_fixed_PBE_geometry", encode(scope), 0))
        imports.append(dict(calculation_id=calc, phase="AgF", observations=3, source_audit=relative))
    return imports
