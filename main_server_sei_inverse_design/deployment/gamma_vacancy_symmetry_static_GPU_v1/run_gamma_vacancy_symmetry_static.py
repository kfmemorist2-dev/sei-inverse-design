"""Run a paired dual-GPU static check of the gamma vacancy symmetry map."""

import hashlib
import json
import os
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np


PACKAGE = Path(__file__).resolve().parent
ROOT = Path("<MAIN_SERVER_ROOT>/sei_inverse_design")
LIMITS = {"energy_eV": .001, "force_eV_A": .0001, "stress_GPa": .01}
PUBLIC = {
    "POSCAR", "CONTCAR", "INCAR", "KPOINTS", "vasprun.xml", "OUTCAR", "OSZICAR", "vasp.stdout",
    "GPU_backend.json", "MPI_transport.json", "completed.json", "input_text_encoding.json",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compare(source, transformed, indices, rotation):
    indices = np.array(indices)
    rotation = np.array(rotation)
    if set(indices) != set(range(127)) or not np.allclose(rotation.T @ rotation, np.eye(3), atol=1e-9):
        raise ValueError("Invalid atom permutation or force rotation")
    expected_forces = np.array(source["force_eV_A"])[indices] @ rotation
    expected_stress = rotation.T @ np.array(source["stress_GPa"]) @ rotation
    observed = dict(
        energy_eV=abs(source["energy_eV"] - transformed["energy_eV"]),
        force_eV_A=float(np.max(np.abs(expected_forces - np.array(transformed["force_eV_A"])))),
        stress_GPa=float(np.max(np.abs(expected_stress - np.array(transformed["stress_GPa"])))),
    )
    if not np.isfinite(list(observed.values())).all():
        raise ValueError("Invalid static difference")
    return dict(difference=observed, limits=LIMITS,
                matched_static_pair_pass=all(observed[key] <= target for key, target in LIMITS.items()))


def read_static(leaf, case, cfg):
    from ase.geometry import find_mic
    from ase.io import read
    from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
    from queue_dedicated_DFT_parity import charge_and_result
    from vasp_runtime_precision_contract import require_actual_ediff

    xml = (leaf / "vasprun.xml").read_bytes()
    require_same_paw(xml, cfg["expected_PAW_signature"])
    outcar = (leaf / "OUTCAR").read_bytes()
    require_normal_gpu_termination(outcar, (leaf / "vasp.stdout").read_bytes())
    root = ET.fromstring(xml)

    def p(key):
        return root.find(f"parameters//i[@name='{key}']").text.strip()

    require_actual_ediff(outcar, 1e-8, p("EDIFF"))
    for key, val in dict(IBRION=-1, NSW=0, ISIF=2, NELECT=606, ENMAX=1050, ISYM=0, ISPIN=1).items():
        if float(p(key)) != val:
            raise ValueError(f"Unexpected static runtime parameter {key}")
    if p("GGA") != "PE" or any(p(key) != "F" for key in ("LHFCALC", "LDAU", "LSORBIT", "LNONCOLLINEAR")):
        raise ValueError("Actual Hamiltonian differs from scalar PBE")
    if list(map(int, root.find("kpoints/generation/v[@name='divisions']").text.split())) != [4, 4, 4]:
        raise ValueError("Actual k grid changed")
    record, = root.findall("calculation")
    if not 0 < len(record.findall("scstep")) < int(p("NELM")):
        raise ValueError("Static SCF did not close")
    modeled = read(PACKAGE / case / "POSCAR", format="vasp")
    actual = read(leaf / "vasprun.xml", format="vasp-xml")
    _, distances = find_mic(actual.positions - modeled.positions, modeled.cell, pbc=True)
    if (actual.get_chemical_symbols() != modeled.get_chemical_symbols()
            or not np.allclose(actual.cell.array, modeled.cell.array, atol=1e-7, rtol=0)
            or distances.max() > 1e-6):
        raise ValueError("Static relaxation or atom ordering changed the frozen test")
    result = charge_and_result(leaf)
    if result["charge_e"] != -1 or result["NELECT"] != 606 or len(result["forces_eV_A"]) != 127:
        raise ValueError("The frozen calculation changed the vacancy charge")
    return dict(
        atom_count=127, charge_e=-1, energy_eV=result["energy_eV"], force_eV_A=result["forces_eV_A"].tolist(),
        stress_GPa=(-.1 * result["stress_VASP_kbar"]).tolist(), XML_sha256=sha(leaf / "vasprun.xml"),
    )


def main():
    from crystal_level1_contract import require_GPU_environment
    from run_bulk_pilot import run

    require_GPU_environment(os.environ)
    if len(os.environ["CUDA_VISIBLE_DEVICES"].split(",")) != 2 or os.environ.get("SLURM_NTASKS") != "2":
        raise RuntimeError("Two GPUs and two MPI ranks required")
    manifest = PACKAGE / "manifest.json"
    cfg = json.loads(manifest.read_bytes())
    if sha(manifest) != os.environ["SEI_GAMMA_PARITY_MANIFEST"]:
        raise ValueError("Unexpected package manifest")
    for name, expected in cfg["files"].items():
        if sha(PACKAGE / name) != expected:
            raise ValueError(f"Frozen input changed: {name}")
    approval = json.loads(Path(os.environ["SEI_VASP_GPU_APPROVAL"]).read_bytes())
    if not approval["accepted"] or approval["binary_sha256"] != cfg["required_GPU_binary_sha256"]:
        raise ValueError("Approved GPU binary changed")
    paw = ROOT / cfg["private_PAW_source"]
    if sha(paw) != cfg["expected_PAW_sha256"]:
        raise ValueError("PAW hash differs from original gamma package")
    work = ROOT / "campaigns" / PACKAGE.name / ("job_" + os.environ["SLURM_JOB_ID"])
    work.mkdir(parents=True)
    status = {"state": "ready", "static_cases": {}, "relaxed_endpoint_admitted": False}
    try:
        for case in ("canonical", "mapped_site26"):
            leaf = work / case
            leaf.mkdir()
            for name in ("INCAR", "KPOINTS"):
                shutil.copy2(PACKAGE / name, leaf / name)
            run(leaf, PACKAGE / case / "POSCAR", paw)
            status["static_cases"][case] = read_static(leaf, case, cfg)
        transformed = cfg["operation"]
        rows = status["static_cases"]
        status["parity"] = compare(rows["canonical"], rows["mapped_site26"], cfg["order_in_target"],
                                   transformed["cartesian_rotation"])
        status["state"] = "closed_requires_independent_raw_audit"
        if not status["parity"]["matched_static_pair_pass"]:
            raise ValueError("Frozen symmetry parity did not meet numerical target")
    except Exception as exc:
        status.update(state="requires_review", error=str(exc))
        raise
    finally:
        result = work / "status.json"
        result.write_text(json.dumps(status, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        archive = work / "public_raw.zip"
        with ZipFile(archive, "x", ZIP_DEFLATED) as raw:
            for path in (result, manifest, Path(__file__)):
                raw.write(path, path.name)
            for path in sorted(work.glob("*/*")):
                if path.name in PUBLIC:
                    raw.write(path, path.relative_to(work).as_posix())
        (work / "archive_receipt.json").write_text(json.dumps(dict(bytes=archive.stat().st_size, sha256=sha(archive))))


if __name__ == "__main__":
    main()
