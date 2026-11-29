"""Independently replay the first two clamped oxalate strain snapshots on GPU."""

import hashlib
import json
import os
import re
import shutil
import tarfile
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np

from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from queue_dedicated_DFT_parity import charge_and_result
from run_bulk_pilot import run


PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]
LIMITS = {"energy_eV_atom": 1e-5, "force_eV_A": 1e-3, "stress_GPa": 0.01}
PUBLIC_FILES = {
    "INCAR", "KPOINTS", "POSCAR", "CONTCAR", "OUTCAR", "OSZICAR", "vasprun.xml", "vasp.stdout",
    "GPU_backend.json", "input_text_encoding.json", "completed.json", "gpu_resources.txt",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, value):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def compare(folder, point, config):
    xml = (folder / "vasprun.xml").read_bytes()
    require_same_paw(xml, config["expected_PAW_signature"])
    stdout = (folder / "vasp.stdout").read_bytes()
    outcar = (folder / "OUTCAR").read_bytes()
    require_normal_gpu_termination(outcar, stdout)
    expected_ediff = float(config["fixed_electronic_INCAR_tags"]["EDIFF"])
    actual_ediff, = re.findall(rb"\bEDIFF\s*=\s*([^\s]+)\s+stopping-criterion for ELM", outcar)
    if float(actual_ediff) != expected_ediff:
        raise ValueError("Actual OUTCAR electronic threshold differs")
    ended, = re.findall(
        rb"(?m)^DAV:\s+\d+\s+\S+\s+(\S+)\s+(\S+)[^\r\n]*\r?\n\s*\d+\s+F=",
        (folder / "OSZICAR").read_bytes(),
    )
    if max(abs(float(value)) for value in ended) >= expected_ediff:
        raise ValueError("Final electronic differences exceed EDIFF")
    result = charge_and_result(folder)
    if result["charge_e"] != 0 or result["NELECT"] != float(config["fixed_electronic_INCAR_tags"]["NELECT"]):
        raise ValueError("Unexpected charge or electron count")
    for name in ("INCAR", "KPOINTS", "POSCAR"):
        original = point["POSCAR"] if name == "POSCAR" else name
        executed = (folder / name).read_bytes()
        if executed != (PACKAGE / original).read_bytes().replace(b"\r\n", b"\n"):
            raise ValueError(f"Executed {name} differs from frozen input")
    record, = ET.fromstring(xml).findall("calculation")
    angles = record.find("structure/crystal/varray[@name='basis']")
    coordinates = record.find("structure/varray[@name='positions']")
    from ase.io import read
    atoms = read(folder / "POSCAR", format="vasp")
    lattice = np.array([[float(x) for x in v.text.split()] for v in angles])
    positions = np.array([[float(x) for x in v.text.split()] for v in coordinates])
    delta = positions - atoms.get_scaled_positions(wrap=False)
    if (not np.allclose(lattice, atoms.cell.array, rtol=0, atol=1e-7)
            or np.max(np.abs(delta - np.rint(delta))) > 1e-7):
        raise ValueError("Static replay changed the strain geometry")
    forces = result["forces_eV_A"]
    stress = -0.1 * result["stress_VASP_kbar"]
    free_energy = float(record.find("energy/i[@name='e_fr_energy']").text)
    deltas = {
        "energy_eV_atom": abs(free_energy - point["native_free_energy_eV"]) / len(atoms),
        "force_eV_A": float(np.max(np.abs(forces - point["native_force_eV_A"]))),
        "stress_GPa": float(np.max(np.abs(stress - point["native_Cauchy_stress_GPa"]))),
    }
    return {
        "source_xml_block_one_based": point["source_xml_block_one_based"],
        "maximum_absolute_differences": deltas,
        "clamped_static_parity_passed": all(deltas[key] <= limit for key, limit in LIMITS.items()),
        "raw_XML_sha256": sha(folder / "vasprun.xml"),
    }


def main():
    settings = ("SLURM_JOB_ID", "CUDA_VISIBLE_DEVICES", "SEI_VASP_GPU_APPROVAL", "SEI_REPLAY_MANIFEST_SHA256")
    if not all(os.getenv(key) for key in settings):
        raise RuntimeError("Approved Slurm GPU allocation and frozen manifest required")
    config = json.loads((PACKAGE / "manifest.json").read_bytes())
    if sha(PACKAGE / "manifest.json") != os.environ["SEI_REPLAY_MANIFEST_SHA256"]:
        raise ValueError("Manifest changed")
    for name, digest in config["files"].items():
        if sha(PACKAGE / name) != digest:
            raise ValueError(f"Frozen input changed: {name}")
    runtime = json.loads(Path(os.environ["SEI_VASP_GPU_APPROVAL"]).read_bytes())
    if not runtime["accepted"] or runtime["binary_sha256"] != config["required_GPU_binary_sha256"]:
        raise ValueError("Approved GPU differs from source binary")
    work = ROOT / "campaigns" / config["case"] / ("job_" + os.environ["SLURM_JOB_ID"])
    work.mkdir(parents=True)
    state = {"stage": "starting", "criteria": LIMITS, "points": [], "scientific_admission": False}
    save(work / "status.json", state)
    potcar = work / "POTCAR"
    try:
        pieces = []
        with tarfile.open(config["PAW_archive"], "r:gz") as archive:
            for entry in config["PAW_metadata"]:
                data = archive.extractfile(entry["species"] + "/POTCAR").read()
                if hashlib.sha256(data).hexdigest() != entry["sha256"]:
                    raise ValueError("Frozen PAW digest mismatch")
                pieces.append(data)
        potcar.write_bytes(b"".join(pieces))
        pairs = set(config["first_parity_pair_XML_blocks"])
        for point in config["points"]:
            block = point["source_xml_block_one_based"]
            if block not in pairs:
                continue
            folder = work / f"block_{block:02d}"
            folder.mkdir()
            mem_available = int(re.search(r"(?m)^MemAvailable:\s+(\d+)", Path("/proc/meminfo").read_text())[1])
            (folder / "gpu_resources.txt").write_text(f"MemAvailable_kib_before_start={mem_available}\n")
            if mem_available < 40 * 1024**2:
                raise RuntimeError("Less than 40 GiB available host memory before the isolated static")
            for name in ("INCAR", "KPOINTS"):
                shutil.copy2(PACKAGE / name, folder / name)
            state.update(stage="running_single_static", active_XML_block=block)
            save(work / "status.json", state)
            run(folder, PACKAGE / point["POSCAR"], potcar)
            state["points"].append(compare(folder, point, config))
            save(work / "status.json", state)
        passed = len(state["points"]) == len(pairs) and all(
            row["clamped_static_parity_passed"] for row in state["points"])
        state.update(stage="static_parity_closed" if passed else "static_parity_outside_tolerance")
        if not passed:
            raise ValueError("Check native-versus-standalone electronic symmetry before extending the replay")
    except Exception as error:
        state.update(stage="requires_review", error=str(error))
        raise
    finally:
        save(work / "status.json", state)
        temporary = work / "public_raw.tmp"
        with ZipFile(temporary, "w", ZIP_DEFLATED) as archive:
            archive.write(work / "status.json", "status.json")
            archive.write(PACKAGE / "manifest.json", "manifest.json")
            archive.write(Path(__file__), "executed_driver.py")
            for path in sorted(work.glob("block_*/*")):
                if path.name in PUBLIC_FILES:
                    archive.write(path, path.relative_to(work).as_posix())
        target = work / "public_raw.zip"
        temporary.replace(target)
        save(work / "archive_receipt.json", {"sha256": sha(target), "bytes": target.stat().st_size})


if __name__ == "__main__":
    main()
