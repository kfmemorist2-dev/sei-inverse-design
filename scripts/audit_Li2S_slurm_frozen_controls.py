"""Independently replay Li2S orientation parity and Li2S or Li2O matched-grid controls."""

import argparse
import io
import json
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path, PurePosixPath

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.io.vasp import Incar

from audit_Li2S_size_periodic_graph import ROOT, checked, sha
from audit_LiF_symmetry_generator_outputs import compare_transformed, verify_query_geometry
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from recorded_input_encoding_contract import require_recorded_LF_input
from vasp_runtime_precision_contract import require_actual_ediff

CASES = {
    "rotation": ("Li2S80_rotated_force_checks_GPU_v1", "Li2S80_rotated_force_checks_GPU_submission.json"),
    "matched_size": ("Li2S_matched_k_size_controls_GPU_v1", "Li2S_matched_k_size_controls_GPU_submission.json"),
    "oxide_matched_size": ("Li2O_matched_k_size_controls_GPU_v1", "Li2O_matched_k_size_controls_GPU_submission.json"),
    "oxide_common_core": ("Li2O_common_core_size_GPU_v1", "Li2O_common_core_size_GPU_submission.json"),
}


def replay(raw, prefix, folder, model, manifest_inputs, job=None, expected_binary=None):
    inputs = {}
    package_prefix = Path(manifest_inputs["package"])
    for name in ("POSCAR", "INCAR", "KPOINTS"):
        key = (folder / name).relative_to(package_prefix).as_posix()
        expected_hash = manifest_inputs["files"][key]
        frozen = checked(folder / name, expected_hash)
        executed = raw.read(prefix + name)
        if frozen != executed:
            encoding = json.loads(raw.read(prefix + "input_text_encoding.json"))
            require_recorded_LF_input(name, frozen, executed, expected_hash, encoding)
        inputs[name] = executed
    outcar = raw.read(prefix + "OUTCAR")
    require_normal_gpu_termination(outcar, raw.read(prefix + "vasp.stdout"))
    assert b"aborting loop because EDIFF is reached" in outcar
    if job is not None:
        backend = json.loads(raw.read(prefix + "GPU_backend.json"))
        assert backend["Slurm_job_id"] == str(job) and backend["binary_sha256"] == expected_binary
        assert not backend["CPU_fallback_allowed"] and backend["CUDA_VISIBLE_DEVICES"]
    xml = raw.read(prefix + "vasprun.xml")
    signature = require_same_paw(xml, model["PAW_signature"])
    root = ET.fromstring(xml)
    runtime = {node.attrib["name"]: node.text.strip() for node in root.findall("parameters//i") if node.text}
    inc = Incar.from_str(inputs["INCAR"].decode())
    assert (inc["ENCUT"], inc["NELECT"], inc["EDIFF"]) == (model["ENCUT_eV"], model["NELECT"], model["EDIFF_eV"])
    assert all(float(runtime[key]) == inc[key] for key in ("NELECT", "NSW", "IBRION", "ISYM", "ISPIN", "ISMEAR", "NELM"))
    assert (inc["NSW"], inc["IBRION"], inc["ISYM"], inc["ISPIN"], model["charge_e"]) == (0, -1, 0, 1, -1)
    assert float(runtime["ENMAX"]) == model["ENCUT_eV"] and runtime["GGA"] == "PE"
    assert sum(x["valence"] * x["atomspertype"] for x in signature) - inc["NELECT"] == model["charge_e"]
    assert all(runtime[key].upper() in {"F", "FALSE", ".FALSE."} for key in ("LHFCALC", "LSORBIT", "LNONCOLLINEAR", "LDAU"))
    require_actual_ediff(outcar, model["EDIFF_eV"], runtime["EDIFF"])
    assert unshifted_gamma_mesh(inputs["KPOINTS"].decode()) == model["kmesh"]
    actual_mesh = list(map(int, root.findtext("kpoints/generation/v[@name='divisions']").split()))
    assert actual_mesh == model["kmesh"]
    step, = root.findall("calculation")
    assert 0 < len(step.findall("scstep")) < int(runtime["NELM"])
    expected = read(io.StringIO(inputs["POSCAR"].decode()), format="vasp")
    atoms = read(io.BytesIO(xml), format="vasp-xml")
    assert len(atoms) == model["atoms"] and atoms.get_chemical_symbols() == expected.get_chemical_symbols()
    assert np.allclose(atoms.cell, expected.cell, atol=1e-7, rtol=0)
    displacement = float(np.max(find_mic(atoms.positions - expected.positions, expected.cell, pbc=True)[1]))
    assert displacement <= 1e-6
    e0 = float(step.findtext("energy/i[@name='e_0_energy']"))
    forces = atoms.get_forces()
    assert np.isfinite(e0) and np.isfinite(forces).all() and np.isfinite(atoms.get_stress()).all()
    return dict(energy_eV=e0, forces_eV_A=forces.tolist(), cell_A=atoms.cell.array.tolist(),
                positions_A=atoms.positions.tolist(), symbols=atoms.get_chemical_symbols(), XML_sha256=sha(xml),
                actual_kmesh=actual_mesh, static_geometry_max_displacement_A=displacement,
                SCF_iterations=len(step.findall("scstep")))


def audit_case(path, cfg, manifest, package, array, ledger):
    receipt = json.loads(path.read_bytes())
    index, job = (receipt[key] for key in ("index", "source_job"))
    entry = cfg["materials"][index]
    assert (receipt["array_job"], entry["index"], receipt["material_id"], receipt["worker_exit_code"]) == (
        array, index, entry["material_id"], 0,
    )
    selected = next(row for row in ledger if row.startswith(f"{array}_{index}|{job}|COMPLETED|0:0|"))
    archive_path = path.with_suffix(".zip")
    assert archive_path.stat().st_size == receipt["bytes"]
    assert sha(archive_path.read_bytes()) == receipt["sha256"]
    model = cfg | entry.get("model", {})
    model["charge_e"] = -1
    base = f"deployment/{package.name}/"
    prefix = f"campaigns/{cfg['case']}/{entry['case']}/job_{job}/"
    with zipfile.ZipFile(archive_path) as raw:
        names = raw.namelist()
        assert len(names) == len(set(names)) and not any(
            PurePosixPath(name).is_absolute() or ".." in PurePosixPath(name).parts
            or PurePosixPath(name).name in {"POTCAR", "WAVECAR", "CHG", "CHGCAR", "WAVEDER"} for name in names
        )
        assert raw.read(base + "manifest.json") == manifest
        for name, digest in cfg["files"].items():
            assert digest == sha(raw.read(base + name)) == sha((package / name).read_bytes())
        driver = "run_Li2S80_rotated_force_checks.py"
        assert raw.read(prefix + "executed_driver.py") == raw.read(base + driver)
        state = json.loads(raw.read(prefix + "status.json"))
        assert state["job"] == str(job) and state["manifest_sha256"] == sha(manifest)
        assert state["stage"] == "closed_comparison_requires_independent_raw_audit" and not state["property_admitted"]
        result = json.loads(raw.read(prefix + "result.json"))
        assert result["requires_independent_raw_audit"] and not result["property_admitted"]
        assert result["points"] == json.loads(raw.read(prefix + "partial_result.json"))
        calls = {}
        assert set(result["points"]) == {record["folder"] for record in model["records"]}
        for record in model["records"]:
            label = record["folder"]
            folder = package / entry.get("input_folder", "") / label
            call = replay(raw, prefix + label + "/", folder, model, dict(package=package, files=cfg["files"]),
                          job, cfg["required_GPU_binary_sha256"])
            saved = result["points"][label]
            assert call["XML_sha256"] == saved["XML_sha256"] and abs(call["energy_eV"] - saved["energy_eV"]) < 1e-9
            assert np.allclose(call["forces_eV_A"], saved["forces_eV_A"], atol=1e-9, rtol=0)
            calls[label] = call
    diagnostics = {}
    if model.get("rotations"):
        for axis, operator in model["rotations"].items():
            for point in ("initial", "saddle"):
                label = f"{axis}_{point}"
                atoms = read(package / label / "POSCAR", format="vasp")
                reference = calls[f"x_{point}"]
                residual = verify_query_geometry(atoms, reference, operator)
                parity = compare_transformed(
                    calls[label]["energy_eV"], calls[label]["forces_eV_A"], reference, operator,
                    model["nominal_energy_limit_eV"], model["nominal_force_component_limit_eV_A"],
                )
                diagnostics[label] = dict(geometric_rotation_residual_A=residual, **parity)
    else:
        diagnostics["frozen_saddle_minus_initial_eV"] = calls["saddle"]["energy_eV"] - calls["initial"]["energy_eV"]
    return entry["case"], dict(scheduler=selected, archive_sha256=receipt["sha256"], calls=calls, diagnostics=diagnostics)


def main():
    if not __debug__:
        raise RuntimeError("Raw audits require Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=CASES)
    parser.add_argument("receipts", type=Path)
    parser.add_argument("accounting", type=Path, help="sacct -X -n -P -o JobID,JobIDRaw,State,ExitCode,NodeList")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if not args.receipts.is_dir():
        parser.error("Receipts directory missing")
    name, receipt_path = CASES[args.mode]
    submission = json.loads((ROOT / "results" / receipt_path).read_text(encoding="utf-8-sig"))
    package = ROOT / "deployment" / name
    manifest = checked(package / "manifest.json", submission["manifest_sha256"])
    cfg = json.loads(manifest)
    ledger = args.accounting.read_text(encoding="utf-8-sig").splitlines()
    completed = {}
    for receipt in sorted(args.receipts.glob("job*.json")):
        case, proof = audit_case(receipt, cfg, manifest, package, submission["job"], ledger)
        if case in completed:
            raise ValueError(f"Duplicate completed case: {case}")
        completed[case] = proof
    size_gap = None
    if args.mode in {"matched_size", "oxide_matched_size", "oxide_common_core"} and set(completed) == {"size23", "size80"}:
        size_gap = completed["size23"]["diagnostics"]["frozen_saddle_minus_initial_eV"] - (
            completed["size80"]["diagnostics"]["frozen_saddle_minus_initial_eV"]
        )
    result = dict(
        mode=args.mode, array_job=submission["job"], audited_cases=completed,
        pending_cases=[item["case"] for item in cfg["materials"] if item["case"] not in completed],
        matched_size_small_minus_large_frozen_energy_difference_eV=size_gap,
        stronger_settings_reoptimized_NEB=False, kinetic_network_verified=False, ionic_conductivity_S_cm=None,
    )
    with args.output.open("x", encoding="utf-8") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")


if __name__ == "__main__":
    main()
