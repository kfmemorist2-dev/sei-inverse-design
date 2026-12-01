"""Calculate a single frozen AgF shear point on an allocated approved GPU."""
import hashlib
import json
import os
import shutil
import tarfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from ase.geometry import find_mic
from ase.io import read

from crystal_level1_contract import require_GPU_environment
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from run_bulk_pilot import run

ROOT = Path("<MAIN_SERVER_ROOT>/sei_inverse_design")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    require_GPU_environment(os.environ)
    package = Path(__file__).resolve().parent
    manifest = package / "manifest.json"
    config = json.loads(manifest.read_bytes())
    for name, digest in config["files"].items():
        if sha(package / name) != digest:
            raise ValueError(f"Frozen input changed: {name}")
    approval = json.loads(Path(os.environ["SEI_VASP_GPU_APPROVAL"]).read_bytes())
    if approval["binary_sha256"] != config["required_GPU_binary_sha256"]:
        raise ValueError("Unexpected GPU binary")
    index = int(os.environ["SLURM_ARRAY_TASK_ID"])
    entry = config["materials"][index]
    job = os.environ["SLURM_JOB_ID"]
    frozen = package / entry["case"]
    work = ROOT / "campaigns" / config["case"] / entry["case"] / f"job_{job}"
    work.mkdir(parents=True)
    shutil.copy2(__file__, work / "executed_driver.py")
    leaf = work / "static"
    leaf.mkdir()
    for name in ("INCAR", "KPOINTS"):
        shutil.copy2(frozen / name, leaf / name)
    paw = work / "POTCAR"
    with tarfile.open(config["PAW_archive"], "r:gz") as archive, paw.open("wb") as handle:
        for dataset in config["PAW_metadata"]:
            data = archive.extractfile(dataset["species"] + "/POTCAR").read()
            if hashlib.sha256(data).hexdigest() != dataset["sha256"]:
                raise ValueError("Private PAW component differs")
            handle.write(data)
    result = run(leaf, frozen / "POSCAR", paw)
    xml = (leaf / "vasprun.xml").read_bytes()
    require_same_paw(xml, config["expected_PAW_signature"])
    require_normal_gpu_termination((leaf / "OUTCAR").read_bytes(), (leaf / "vasp.stdout").read_bytes())
    tree = ET.fromstring(xml)
    for key, expected in dict(NELECT=18, EDIFF=1e-8, ENMAX=entry["ENCUT_eV"],
                              IBRION=-1, NSW=0, ISPIN=1).items():
        actual = float(tree.find(f"parameters//i[@name='{key}']").text)
        if not np.isclose(actual, expected, rtol=0, atol=1e-15):
            raise ValueError(f"Runtime {key} differs from frozen input")
    mesh = list(map(int, tree.find("kpoints/generation/v[@name='divisions']").text.split()))
    if mesh != entry["mesh"] or result["ionic_steps"] != 1:
        raise ValueError("Actual static stage or k mesh differs")
    atoms = read(leaf / "vasprun.xml", format="vasp-xml")
    start = read(frozen / "POSCAR", format="vasp")
    if atoms.get_chemical_symbols() != start.get_chemical_symbols() or not np.allclose(atoms.cell, start.cell, rtol=0, atol=1e-7):
        raise ValueError("Prescribed shear geometry differs")
    if max(find_mic(atoms.positions - start.positions, start.cell, pbc=True)[1]) > 1e-6:
        raise ValueError("Affinely strained sites moved")
    free_energy = float(tree.find("calculation/energy/i[@name='e_fr_energy']").text)
    report = dict(job=job, index=index, entry=entry, package_manifest_sha256=sha(manifest),
                  actual_free_energy_eV=free_energy, XML_sha256=sha(leaf / "vasprun.xml"),
                  force_gate_passed=result["max_force_eV_A"] <= .005,
                  scientific_admission=False, **result)
    (work / "result.json").write_text(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
