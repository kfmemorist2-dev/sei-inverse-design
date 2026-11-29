"""Reconstruct the 50-atom LiF/Li2S parent relaxation from archived VASP outputs."""

import argparse
import hashlib
import io
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.io.vasp import Incar

from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from periodic_DFT_contract import assess_relaxed
from vasp_runtime_precision_contract import require_actual_ediff


ROOT = Path(__file__).resolve().parents[1]
CASE = "periodic_LiF050_Li2S_parent_Slurm_v1"
PACKAGE = ROOT / "deployment" / CASE
RESULTS = ROOT / "results"
FILES = {"INCAR", "KPOINTS", "POSCAR", "CONTCAR", "OUTCAR", "OSZICAR", "vasprun.xml", "vasp.stdout",
         "GPU_backend.json", "completed.json", "input_text_encoding.json"}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def structure(data):
    return read(io.StringIO(data.decode()), format="vasp")


def match_geometry(a, b):
    if a.get_chemical_symbols() != b.get_chemical_symbols() or not np.allclose(a.cell, b.cell, atol=1e-7, rtol=0):
        raise ValueError("Cell or atom order changed")
    if np.max(find_mic(a.positions - b.positions, a.cell, pbc=True)[1]) > 1e-6:
        raise ValueError("Geometry differs under periodic minimum-image mapping")


def quantum_point(bundle, prefix, cfg, expected_incar, expected_mesh, static):
    data = bundle.read(prefix + "vasprun.xml")
    root = ET.fromstring(data)
    paw = require_same_paw(data, cfg["PAW_signature"])
    outcar = bundle.read(prefix + "OUTCAR")
    require_normal_gpu_termination(outcar, bundle.read(prefix + "vasp.stdout"))
    runtime = {x.attrib["name"]: x.text.strip() for x in root.findall("parameters//i") if x.text}
    mesh = [int(x) for x in root.findtext("kpoints/generation/v[@name='divisions']").split()]
    if mesh != expected_mesh or unshifted_gamma_mesh(bundle.read(prefix + "KPOINTS").decode()) != expected_mesh:
        raise ValueError("Actual mesh differs")
    if Incar.from_str(bundle.read(prefix + "INCAR").decode()) != expected_incar:
        raise ValueError("Executed INCAR differs from the frozen policy")
    for tag in ("NELECT", "ISPIN", "ISYM", "IBRION", "ISIF", "NSW", "NELM"):
        if tag in expected_incar and float(runtime[tag]) != expected_incar[tag]:
            raise ValueError(f"VASP runtime ignored {tag}")
    if (float(runtime["ENMAX"]) != expected_incar["ENCUT"] or runtime["GGA"] != "PE"
            or sum(s["atomspertype"] * s["valence"] for s in paw) != float(runtime["NELECT"])):
        raise ValueError("Actual cutoff, exchange correlation, or calculated charge differs")
    require_actual_ediff(outcar, expected_incar["EDIFF"], runtime["EDIFF"])
    scf = re.findall(
        rb"(?m)^DAV:\s+\d+\s+\S+\s+(\S+)\s+(\S+)[^\r\n]*\r?\n\s*\d+\s+F=",
        bundle.read(prefix + "OSZICAR"),
    )
    steps = root.findall("calculation")
    if (len(scf) != len(steps) or not 1 <= len(steps) <= (1 if static else expected_incar["NSW"])
            or any(max(abs(float(a)), abs(float(b))) >= expected_incar["EDIFF"] for a, b in scf)):
        raise ValueError("Raw electronic or ionic step closure differs")
    seed = structure(bundle.read(prefix + "POSCAR"))
    final = structure(bundle.read(prefix + "CONTCAR"))
    actual = read(io.BytesIO(data), format="vasp-xml")
    match_geometry(final, actual)
    if static:
        match_geometry(seed, final)
    last = steps[-1]
    stress = np.array([[float(v) for v in row.text.split()] for row in last.findall("varray[@name='stress']/v")])
    values = dict(forces_eV_A=actual.get_forces(), stress_VASP_compressive_GPa=.1 * stress)
    gate = assess_relaxed(values, cfg["thresholds"])
    return dict(energy_eV=float(last.findtext("energy/i[@name='e_0_energy']")), XML_sha256=sha(data),
                CONTCAR_sha256=sha(bundle.read(prefix + "CONTCAR")), **gate)


def audit(path, sidecar, submission, account):
    manifest = (PACKAGE / "manifest.json").read_bytes()
    cfg = json.loads(manifest)
    job = submission["job"]
    if len(account) != 4 or account[0] != str(job) or account[1:3] != ["COMPLETED", "0:0"]:
        raise ValueError("Eligible terminal Slurm result required")
    if path.stat().st_size != sidecar["bytes"] or sha(path.read_bytes()) != sidecar["sha256"]:
        raise ValueError("Public archive receipt differs")
    if sha(manifest) != submission["manifest_sha256"]:
        raise ValueError("Frozen submission differs")
    with ZipFile(path) as raw:
        names = raw.namelist()
        package_files = {"package/" + name for name in [*cfg["files"], "manifest.json"]}
        if len(names) != len(set(names)) or any(
            name not in package_files and name != "status.json"
            and (len(name.split("/")) != 2 or name.split("/")[1] not in FILES
                 or not re.fullmatch(r"relax_\d{2}|final_static", name.split("/")[0]))
            for name in names
        ):
            raise ValueError("Unexpected archive member")
        if raw.read("package/manifest.json") != manifest:
            raise ValueError("Archived frozen package differs")
        for name, digest in cfg["files"].items():
            if sha(raw.read("package/" + name)) != digest or sha((PACKAGE / name).read_bytes()) != digest:
                raise ValueError(f"Changed package member: {name}")
        reported = json.loads(raw.read("status.json"))
        if reported["job"] != str(job) or reported["parent_admitted"] or reported["elastic_tensor_admitted"]:
            raise ValueError("Worker provenance or scientific gate differs")
        expected_mesh = unshifted_gamma_mesh((PACKAGE / "KPOINTS").read_text())
        unperturbed = (PACKAGE / "POSCAR").read_bytes()
        consecutive = 0
        checks = []
        for i, row in enumerate(reported["rows"], 1):
            point = row["point"]
            static = point == "final_static"
            if static != (consecutive == 2) or (not static and point != f"relax_{i:02d}"):
                raise ValueError("Incorrect relaxation or final-static ordering")
            prefix = point + "/"
            match_geometry(structure(unperturbed), structure(raw.read(prefix + "POSCAR")))
            backend = json.loads(raw.read(prefix + "GPU_backend.json"))
            if (backend["binary_sha256"] != cfg["required_GPU_binary_sha256"] or backend["Slurm_job_id"] != str(job)
                    or not backend["CUDA_VISIBLE_DEVICES"] or backend["CPU_fallback_allowed"]):
                raise ValueError("Not a force call from the allocated GPU")
            expected = Incar.from_file(PACKAGE / "INCAR")
            expected.update(dict(IBRION=-1, NSW=0, ISIF=2) if static else cfg["relaxation_settings"])
            result = quantum_point(raw, prefix, cfg, expected, expected_mesh, static)
            if any(isinstance(value, float) and not np.isclose(value, row[key], rtol=0, atol=1e-8)
                   or not isinstance(value, float) and value != row[key] for key, value in result.items()):
                raise ValueError("Replayed energies or derivatives differ from the worker record")
            checks.append(dict(point=point, **result))
            unperturbed = raw.read(prefix + "CONTCAR")
            consecutive = consecutive + 1 if result["accepted"] else 0
            if static and i != len(reported["rows"]):
                raise ValueError("Unexpected records after final static")
    passed = bool(checks and checks[-1]["point"] == "final_static" and checks[-1]["accepted"])
    if passed != (reported["stage"] == "closed_requires_raw_audit"):
        raise ValueError("Raw terminal gate disagrees with worker status")
    return dict(source_job=job, scheduler=account, archive_sha256=sidecar["sha256"], raw_points=checks,
                final_static_residual_gate_passed=passed, relaxed_parent_cutoff_kmesh_rechecked=False,
                elastic_tensor_admitted=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collect", action="store_true")
    args = parser.parse_args()
    submission = json.loads((RESULTS / f"{CASE}_submission.json").read_bytes())
    job = submission["job"]
    ledger = subprocess.check_output(["ssh", "-o", "BatchMode=yes", "battery-server",
        f"sacct -X -n -P -j {job} -o JobID,State,ExitCode,NodeList"], text=True)
    account, = (r.split("|") for r in ledger.splitlines() if r.startswith(f"{job}|"))
    if account[1:3] != ["COMPLETED", "0:0"]:
        print(json.dumps(dict(scheduler=account, raw_audit_run=False)))
        return
    dest = RESULTS / CASE / f"job_{job}"
    dest.mkdir(parents=True, exist_ok=True)
    if args.collect:
        for name in ("archive_receipt.json", "public_raw.zip"):
            path = dest / name
            if not path.exists():
                tmp = path.with_suffix(".partial")
                subprocess.run(["scp", "-q", "-o", "BatchMode=yes",
                    f"battery-server:sei_inverse_design/campaigns/{CASE}/job_{job}/{name}", str(tmp)], check=True)
                tmp.replace(path)
    sidecar = json.loads((dest / "archive_receipt.json").read_bytes())
    report = audit(dest / "public_raw.zip", sidecar, submission, account)
    (dest / "audit.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(report))


if __name__ == "__main__":
    main()
