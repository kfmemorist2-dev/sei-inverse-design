"""Collect and independently audit the Slurm Li2O 80-atom pilot CI-NEB."""
import argparse
import hashlib
import io
import json
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path, PurePosixPath

import ase
import numpy as np
from ase.io import read
from ase.mep import NEB
from pymatgen.io.vasp import Incar

from audit_LiF_tight_seeded_NEB_v1 import geometry_equal
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_profile_contract import classify_sampled_profile
from neb_raw_identity_contract import paw_signature, require_normal_gpu_termination, require_same_paw
from queue_dedicated_DFT_parity import charge_and_result
from vasp_runtime_precision_contract import require_actual_ediff


ROOT = Path(__file__).resolve().parents[1]
CASE = "Li2O_80atom_VLi_minus1"
FAMILY = "Li2O_80atom_strict_CI_NEB_GPU_v1"
PACKAGE = ROOT / "deployment" / FAMILY
DEST = ROOT / "results/Li2O_80atom_endpoint_audit_20261120"
CALL_FILES = {"INCAR", "KPOINTS", "POSCAR", "CONTCAR", "OUTCAR", "OSZICAR", "vasprun.xml", "vasp.stdout"}
TERMINAL = {"COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "NODE_FAIL", "OUT_OF_MEMORY", "PREEMPTED"}
CLIMB_FORCE = .04


def sha(data):
    return hashlib.sha256(data).hexdigest()


def source_preflight():
    submission = json.loads((DEST / "NEB_submission.json").read_bytes())
    manifest = (PACKAGE / "manifest.json").read_bytes()
    config = json.loads(manifest)
    if submission["package"] != FAMILY or sha(manifest) != submission["manifest_sha256"]:
        raise ValueError("Submitted manifest differs")
    for name, digest in config["files"].items():
        if sha((PACKAGE / name).read_bytes()) != digest:
            raise ValueError(f"Frozen input differs: {name}")
    audit = json.loads((PACKAGE / "audit.json").read_bytes())
    standalone = (DEST / "audit.json").read_bytes()
    if sha(standalone) != submission["endpoint_audit_sha256"] or json.loads(standalone) != audit["raw_endpoint_audit"]:
        raise ValueError("Original endpoint audit differs")
    meta = audit["metadata"]
    if not audit["ready_for_pilot_NEB"] or (meta["atoms"], meta["NELECT"], meta["charge_e"]) != (80, 322, -1):
        raise ValueError("Expected charged endpoint pair")
    endpoints = []
    signature = paw_signature((PACKAGE / "endpoints/initial/vasprun.xml").read_bytes())
    for label in ("initial", "final"):
        root = PACKAGE / "endpoints" / label
        expected = audit["endpoints"][label]
        require_same_paw((root / "vasprun.xml").read_bytes(), signature)
        q = charge_and_result(root)
        geom = read(root / "vasprun.xml", format="vasp-xml")
        geometry_equal(geom, read(root / "CONTCAR", format="vasp"))
        force = np.linalg.norm(q["forces_eV_A"], axis=1).max()
        if (q["NELECT"] != meta["NELECT"] or q["charge_e"] != meta["charge_e"]
            or len(geom) != meta["atoms"] or not np.isfinite(force) or force > meta["endpoint_force_gate_eV_A"]
            or abs(force - expected["force_eV_A"]) > 1e-7
            or abs(q["energy_eV"] - expected["energy_eV"]) > 1e-7
            or sha((root / "vasprun.xml").read_bytes()) != expected["XML_sha256"]
            or sha((root / "CONTCAR").read_bytes()) != expected["CONTCAR_sha256"]):
            raise ValueError(f"Actual endpoint differs: {label}")
        endpoints.append(geom)
    seed = read(PACKAGE / "initial_images.traj", index=":")
    if len(seed) != 7 or any(a.constraints for a in seed):
        raise ValueError("Expected seven unconstrained IDPP images")
    for image in seed:
        if (image.get_chemical_symbols() != endpoints[0].get_chemical_symbols()
            or not np.allclose(image.cell.array, endpoints[0].cell.array, atol=1e-7, rtol=0)):
            raise ValueError("Seed species or fixed cell differs")
    geometry_equal(seed[0], endpoints[0])
    geometry_equal(seed[-1], endpoints[-1])
    return submission, config, audit, signature, endpoints


def inspect_call(payload, sidecar, meta, signature):
    with zipfile.ZipFile(io.BytesIO(payload)) as raw, tempfile.TemporaryDirectory() as folder:
        names = raw.namelist()
        if set(names) != CALL_FILES or len(names) != len(CALL_FILES):
            raise ValueError("Unexpected or incomplete force-call outputs")
        leaf = Path(folder)
        for name in ("INCAR", "KPOINTS", "POSCAR", "CONTCAR", "vasprun.xml"):
            (leaf / name).write_bytes(raw.read(name))
        xml = raw.read("vasprun.xml")
        outcar = raw.read("OUTCAR")
        require_same_paw(xml, signature)
        require_normal_gpu_termination(outcar, raw.read("vasp.stdout"))
        tree = ET.fromstring(xml)
        inc = Incar.from_file(leaf / "INCAR")
        params = {item.attrib["name"]: item.text.strip() for item in tree.findall("parameters//i") if item.text}
        expected = dict(IBRION=-1, NSW=0, ISYM=0, ISPIN=1, NELM=220, ISMEAR=0, ISTART=0, ICHARG=2)
        if any(inc[key] != value or int(params[key]) != value for key, value in expected.items()):
            raise ValueError("Static force-call branch differs")
        if (inc["ENCUT"] != meta["ENCUT_eV"] or float(params["ENMAX"]) != meta["ENCUT_eV"]
            or inc["EDIFF"] != meta["EDIFF_eV"] or inc["SIGMA"] != .05 or float(params["SIGMA"]) != .05
            or str(inc["GGA"]).upper() != "PE" or params["GGA"].upper() != "PE"
            or inc["LREAL"] is not False or not inc["LASPH"] or not inc["ADDGRID"]
            or str(inc["PREC"]).lower() != "accurate"):
            raise ValueError("Scientific force-call precision differs")
        if any(params[key].upper() not in {"F", "FALSE", ".FALSE."} for key in ("LHFCALC", "LDAU", "LSORBIT", "LNONCOLLINEAR")):
            raise ValueError("Hamiltonian differs")
        require_actual_ediff(outcar, meta["EDIFF_eV"], params["EDIFF"])
        mesh = list(map(int, tree.findtext("kpoints/generation/v[@name='divisions']").split()))
        if mesh != meta["kmesh"] or unshifted_gamma_mesh((leaf / "KPOINTS").read_text()) != mesh:
            raise ValueError("Actual Gamma k mesh differs")
        steps = tree.findall("calculation")
        if len(steps) != 1 or not 0 < len(steps[0].findall("scstep")) < expected["NELM"]:
            raise ValueError("SCF or static-step gate failed")
        q = charge_and_result(leaf)
        atoms = read(leaf / "vasprun.xml", format="vasp-xml")
        geometry_equal(atoms, read(leaf / "POSCAR", format="vasp"))
        geometry_equal(atoms, read(leaf / "CONTCAR", format="vasp"))
        force = float(np.linalg.norm(q["forces_eV_A"], axis=1).max())
        if (len(atoms) != meta["atoms"] or q["NELECT"] != meta["NELECT"] or q["charge_e"] != meta["charge_e"]
            or not np.isfinite(q["forces_eV_A"]).all() or not np.isfinite(q["stress_VASP_kbar"]).all()
            or not np.isfinite(q["energy_eV"]) or abs(q["energy_eV"] - sidecar["energy_eV"]) > 1e-7
            or abs(force - sidecar["max_force_eV_A"]) > 1e-7
            or abs(atoms.get_potential_energy() - q["energy_eV"]) > 1e-6
            or not np.allclose(atoms.get_forces(), q["forces_eV_A"], atol=1e-7, rtol=0)):
            raise ValueError("Actual charge, energies or force order differs")
    return atoms, dict(XML_sha256=sha(xml), OUTCAR_sha256=sha(outcar), max_force_eV_A=force)


def reconstruct(images, evaluated, result):
    if len(images) != 7 or len(evaluated) != 7 or any(a.constraints for a in images):
        raise ValueError("Final trajectory must contain seven unconstrained images")
    for image, actual in zip(images, evaluated):
        geometry_equal(image, actual)
        if (abs(image.get_potential_energy() - actual.get_potential_energy()) > 1e-6
            or not np.allclose(image.get_forces(), actual.get_forces(), atol=1e-7, rtol=0)):
            raise ValueError("Last trajectory image disagrees with raw VASP")
    energies = np.array([a.get_potential_energy() for a in evaluated])
    forces = NEB(images, climb=True, method="improvedtangent", parallel=False).get_forces()
    force = float(np.linalg.norm(forces, axis=1).max())
    if (not result["force_converged"] or not np.isfinite(force) or force > CLIMB_FORCE
        or not np.allclose(energies, result["energies_eV"], atol=1e-7, rtol=0)):
        raise ValueError("Reconstructed full-chain convergence or energies differ")
    profile = classify_sampled_profile(energies)
    barriers = dict(forward_barrier_eV=None, reverse_barrier_eV=None)
    if profile["positive_interior_energy_maximum_resolved"]:
        for direction, label in (("forward", 0), ("reverse", -1)):
            key = direction + "_barrier_eV"
            barriers[key] = float(energies.max() - energies[label])
            if not result["interior_saddle_candidate"] or abs(barriers[key] - result[key]) > 1e-7:
                raise ValueError("Reported interior barrier differs")
    return dict(reconstructed_CI_fmax_eV_A=force, energies_eV=energies.tolist(), profile=profile, **barriers)


def collect_and_audit(setup, login_archive=False):
    submission, config, audit, signature, endpoints = setup
    job, meta_job = int(submission["job"]), int(submission["archive_job"])
    ledger = subprocess.check_output(["ssh", "-o", "BatchMode=yes", "battery-server",
        f"sacct -X -n -P -j {job},{meta_job} -o JobIDRaw,State,ExitCode,NodeList"], text=True)
    rows = {fields[0]:fields for line in ledger.splitlines() if len(fields:=line.split("|")) == 4}
    archive_state = rows.get(str(meta_job), ["", "", ""])[1:3]
    if login_archive:
        if archive_state != ["FAILED", "1:0"]:
            raise ValueError("Login archive recovery requires the failed Slurm archive record")
        meta_job = 0
    elif archive_state != ["COMPLETED", "0:0"]:
        return dict(archive_available=False, scheduler=rows, forward_barrier_eV=None, reverse_barrier_eV=None)
    stem = f"job{job}_archive{meta_job}"
    dest = DEST / stem
    dest.mkdir(exist_ok=True)
    for suffix in (".json", ".zip"):
        path = dest / (stem + suffix)
        if not path.exists():
            pending = path.with_suffix(suffix + ".partial")
            subprocess.run(["scp", "-q", "-o", "BatchMode=yes",
                f"battery-server:<HPC_ROOT>/sei_inverse_design/bundles/{FAMILY}/{path.name}", str(pending)],
                check=True)
            pending.replace(path)
    receipt = json.loads((dest / (stem + ".json")).read_bytes())
    archive = dest / (stem + ".zip")
    with archive.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if ((receipt["source_job"], receipt["metadata_job"]) != (job, meta_job)
        or receipt["scientific_admission"] or digest != receipt["sha256"] or archive.stat().st_size != receipt["bytes"]):
        raise ValueError("Actual archive transfer differs")
    prefix = f"campaigns/charged_NEB_Li2O_80atom_v1/{CASE}/job_{job}/"
    package_prefix = f"deployment/{FAMILY}/"
    archived = dict(archive_available=True, receipt=receipt, forward_barrier_eV=None, reverse_barrier_eV=None,
                    production_transport_admitted=False, ionic_conductivity_S_cm=None)
    if login_archive:
        archived["archive_recovery"] = "Login-node file packaging after Slurm accounting connection failure"
        archived["failed_archive_accounting"] = rows[str(submission["archive_job"])]
    with zipfile.ZipFile(archive) as raw:
        names = raw.namelist()
        if len(set(names)) != receipt["files"] or len(names) != receipt["files"]:
            raise ValueError("Public archive member count differs")
        expected = {package_prefix + name: value for name, value in config["files"].items()}
        expected.update({"executed_archiver.py": config["files"]["archive_terminal.py"],
                         package_prefix+"manifest.json": submission["manifest_sha256"]})
        for name, value in expected.items():
            if sha(raw.read(name)) != value:
                raise ValueError(f"Archive manifest mismatch: {name}")
        for name in set(names) - expected.keys() - {"source_accounting.txt", f"logs/Li2O80_CINEB_{job}.log"}:
            relative = name[len(prefix):]
            if (not name.startswith(prefix) or ".." in PurePosixPath(name).parts or "\\" in name
                or not re.fullmatch(r"(?:image0[1-5]/call_\d+\.(?:zip|json)|[\w.-]+\.(?:json|log|traj|py))", relative)):
                raise ValueError(f"Unexpected archive scope: {name}")
        source = rows[str(job)]
        if (source[1] not in TERMINAL or source[1] != receipt["source_state"]
            or "|".join(source) not in raw.read("source_accounting.txt").decode().splitlines()):
            raise ValueError("Actual terminal source identity differs")
        status = json.loads(raw.read(prefix + "status.json")) if prefix + "status.json" in names else {}
        archived["source_status"] = status
        if source[1:3] != ["COMPLETED", "0:0"] or status.get("stage") != "CI_NEB_complete":
            return archived
        if status["job_id"] != str(job) or status["case"] != CASE or status["production_transport_admitted"]:
            raise ValueError("Actual worker status identity differs")
        provenance = json.loads(raw.read(prefix + "provenance.json"))
        if (provenance["execution_manifest_sha256"] != submission["manifest_sha256"]
            or provenance["GPU_backend"]["binary_sha256"] != config["binary_sha256"]
            or not provenance["GPU_backend"]["accepted"] or provenance["node"] != source[-1]
            or provenance["endpoint_audit"] != audit or provenance["initial_interpolation"] != "IDPP"
            or not provenance["cold_start_every_SCF"] or provenance["PAW_sha256"] != audit["endpoints"]["initial"]["actual_PAW_sha256"]
            or raw.read(prefix+"executed_driver.py") != (PACKAGE / "run.py").read_bytes()):
            raise ValueError("Actual executable, PAW or endpoint provenance differs")
        result = json.loads(raw.read(prefix + "result.json"))
        if result["metadata"] != audit["metadata"] or not result["requires_independent_raw_audit"] or result["production_transport_admitted"]:
            raise ValueError("Actual result scope differs")
        checked = []
        evaluated = []
        for index in range(1, 6):
            call_pattern = re.compile(re.escape(prefix) + rf"image{index:02d}/call_(\d+)\.zip")
            candidates = [(int(match[1]), name) for name in names if (match:=call_pattern.fullmatch(name))]
            number, name = max(candidates)
            payload = raw.read(name)
            sidecar = json.loads(raw.read(name[:-4]+".json"))
            if not sidecar["success"] or sidecar["call"] != number:
                raise ValueError("Final force call failed")
            atoms, proof = inspect_call(payload, sidecar, audit["metadata"], signature)
            evaluated.append(atoms)
            checked.append(dict(image=index, call=number, raw_call_sha256=sha(payload), **proof))
        trajectory = raw.read(prefix + "climb.traj")
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "climb.traj"
            path.write_bytes(trajectory)
            images = read(path, index="-7:")
        archived.update(reconstruct(images, [endpoints[0], *evaluated, endpoints[1]], result))
        archived.update(raw_force_calls=checked, trajectory_sha256=sha(trajectory),
                        local_ASE_version=ase.__version__, source_ASE_version=provenance["ase_version"],
                        complete_path_raw_audited=True, size_and_network_convergence_verified=False)
    return archived


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collect", action="store_true", help="Fetch the completed Slurm archive when available")
    parser.add_argument("--login-archive", action="store_true", help="Collect archive 0 from login-node recovery")
    args = parser.parse_args()
    setup = source_preflight()
    report = dict(source_manifest_sha256=setup[0]["manifest_sha256"], endpoint_and_seed_verified=True,
                  terminal=collect_and_audit(setup, args.login_archive) if args.collect else None)
    (DEST / "NEB_independent_audit.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    print(json.dumps(report, allow_nan=False))


if __name__ == "__main__":
    main()
