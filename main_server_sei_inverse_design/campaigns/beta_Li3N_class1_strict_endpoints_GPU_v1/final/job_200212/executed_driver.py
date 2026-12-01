"""GPU-only bounded endpoint relaxation for a frozen Li-vacancy package."""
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
from pymatgen.io.vasp import Incar

from crystal_level1_contract import require_GPU_environment
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from run_bulk_pilot import run
from vasp_runtime_precision_contract import require_actual_ediff

ROOT = Path("<MAIN_SERVER_ROOT>/sei_inverse_design")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    pending = path.with_suffix(".json.partial")
    pending.write_text(json.dumps(data, indent=2, allow_nan=False))
    pending.replace(path)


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
    entry = config["materials"][int(os.environ["SLURM_ARRAY_TASK_ID"])]
    job = os.environ["SLURM_JOB_ID"]
    folder = package / entry["case"]
    work = ROOT / "campaigns" / config["case"] / entry["case"] / f"job_{job}"
    work.mkdir(parents=True)
    shutil.copy2(__file__, work / "executed_driver.py")
    state = dict(stage="PAW_preflight", job=job, entry=entry, package_manifest_sha256=sha(manifest),
                 endpoint_admitted=False)
    save(work / "status.json", state)
    paw = work / "POTCAR"
    with tarfile.open(config["PAW_archive"], "r:gz") as archive, paw.open("wb") as handle:
        for dataset in config["PAW_metadata"]:
            data = archive.extractfile(dataset["species"] + "/POTCAR").read()
            if hashlib.sha256(data).hexdigest() != dataset["sha256"]:
                raise ValueError("Private PAW component differs")
            handle.write(data)
    if sha(paw) != config["expected_PAW_sha256"]:
        raise ValueError("Combined PAW differs from the matched reference")
    seed = read(folder / "POSCAR", format="vasp")
    species = seed.get_chemical_symbols()
    counts = config.get("species_counts", [["Li", 53], ["O", 27]])
    if species != [symbol for symbol, count in counts for _ in range(count)]:
        raise ValueError("Frozen species or ordering differs")
    if len(counts) != len(config["PAW_metadata"]):
        raise ValueError("Species and PAW metadata lengths differ")
    signature = [
        dict(atomspertype=species.count(symbol), element=symbol, valence=p["ZVAL"], pseudopotential=p["TITEL"])
        for (symbol, _), p in zip(counts, config["PAW_metadata"])
    ]
    template = Incar.from_file(folder / "INCAR")
    rows = []

    def point(label, position, relax):
        target = work / label
        target.mkdir()
        inc = Incar(dict(template))
        inc.update(NSW=config["steps_per_chunk"] if relax else 0, IBRION=2 if relax else -1)
        inc.write_file(target / "INCAR")
        shutil.copy2(folder / "KPOINTS", target / "KPOINTS")
        state.update(stage="actual_GPU", current_call=label)
        save(work / "status.json", state)
        row = run(target, position, paw)
        xml = (target / "vasprun.xml").read_bytes()
        require_same_paw(xml, signature)
        require_normal_gpu_termination((target / "OUTCAR").read_bytes(), (target / "vasp.stdout").read_bytes())
        tree = ET.fromstring(xml)
        for key, expected in dict(NELECT=config["NELECT"], 
                                  ENMAX=config["ENCUT_eV"], IBRION=inc["IBRION"], NSW=inc["NSW"],
                                  ISIF=2, ISPIN=1).items():
            actual = float(tree.find(f"parameters//i[@name='{key}']").text)
            if not np.isclose(actual, expected, rtol=0, atol=1e-15):
                raise ValueError(f"Runtime {key} differs from frozen input")
        require_actual_ediff((target / "OUTCAR").read_bytes(), config["EDIFF_eV"],
                             tree.findtext("parameters//i[@name='EDIFF']"))
        mesh = list(map(int, tree.find("kpoints/generation/v[@name='divisions']").text.split()))
        if mesh != config["kmesh"]:
            raise ValueError("Runtime k mesh differs")
        actual = read(target / "vasprun.xml", format="vasp-xml")
        next_geometry = target / "CONTCAR"
        next_atoms = read(next_geometry, format="vasp")
        start = read(position, format="vasp")
        for atoms in (actual, next_atoms, start):
            if atoms.get_chemical_symbols() != species or not np.allclose(atoms.cell, seed.cell, rtol=0, atol=1e-7):
                raise ValueError("Fixed cell or species changed")
        for check in ((next_atoms,) if relax else (next_atoms, start)):
            if max(find_mic(actual.positions - check.positions, seed.cell, pbc=True)[1]) > 1e-6:
                raise ValueError("Actual final geometry does not match the recorded geometry")
        if not 1 <= row["ionic_steps"] <= (config["steps_per_chunk"] if relax else 1):
            raise ValueError("Actual process exceeds the ionic step bound")
        rows.append(dict(label=label, XML_sha256=sha(target / "vasprun.xml"),
                         CONTCAR_sha256=sha(next_geometry), **row))
        save(work / "partial_result.json", rows)
        return row["max_force_eV_A"] <= config["force_limit_eV_A"], next_geometry

    try:
        position = folder / "POSCAR"
        consecutive = 0
        for index in range(1, config["maximum_chunks"] + 1):
            passed, position = point(f"relax_chunk_{index:02d}", position, True)
            consecutive = consecutive + 1 if passed else 0
            if consecutive == 2:
                break
        else:
            state.update(stage="requires_further_relaxation")
            save(work / "status.json", state)
            return
        passed, _ = point("final_static", position, False)
        if passed and "expected_vacancy_site" in entry:
            from audit_vacancy_endpoints import identify_vacancy
            from pymatgen.core import Structure

            vacancy = identify_vacancy(
                Structure.from_file(package / "perfect_reference_POSCAR"),
                Structure.from_file(work / "final_static/CONTCAR"),
            )
            passed = vacancy["vacancy_site_in_pristine"] == entry["expected_vacancy_site"]
            state["vacancy_audit"] = vacancy
            if not passed:
                state.update(stage="final_vacancy_gate_failed")
                save(work / "status.json", state)
                return
        state.update(stage="closed_requires_independent_raw_audit" if passed else "final_force_gate_failed")
        save(work / "status.json", state)
    except Exception as error:
        state.update(stage="failed_requires_review", error=str(error))
        save(work / "status.json", state)
        raise


if __name__ == "__main__":
    main()
