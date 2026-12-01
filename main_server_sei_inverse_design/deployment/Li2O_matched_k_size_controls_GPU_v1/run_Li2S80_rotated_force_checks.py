"""Run the matched Li2S frozen force calls on the approved Slurm GPU."""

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
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from run_bulk_pilot import run
from vasp_runtime_precision_contract import require_actual_ediff

ROOT = Path("<MAIN_SERVER_ROOT>/sei_inverse_design")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, payload):
    temporary = path.with_suffix(".partial")
    temporary.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    temporary.replace(path)


def comparison(config, completed):
    results = {}
    for axis, operator in config["rotations"].items():
        rotation = np.asarray(operator["Cartesian_rotation"])
        permutation = operator["site_permutation"]
        for geometry in ("initial", "saddle"):
            reference = completed[f"x_{geometry}"]
            observed = completed[f"{axis}_{geometry}"]
            actual = np.asarray(observed["forces_eV_A"])[permutation]
            expected = np.asarray(reference["forces_eV_A"]) @ rotation.T
            results[f"{axis}_{geometry}"] = dict(
                energy_delta_eV=observed["energy_eV"] - reference["energy_eV"],
                max_force_component_delta_eV_A=float(np.max(np.abs(actual - expected))),
            )
    return results


def main():
    require_GPU_environment(os.environ)
    package = Path(__file__).resolve().parent
    manifest = package / "manifest.json"
    config = json.loads(manifest.read_bytes())
    if len(os.environ["CUDA_VISIBLE_DEVICES"].split(",")) != 1 or os.environ["SLURM_NTASKS"] != "1":
        raise ValueError("Expected one GPU and one MPI rank")
    if any(sha(package / name) != digest for name, digest in config["files"].items()):
        raise ValueError("Frozen package hash differs")
    approval = json.loads(Path(os.environ["SEI_VASP_GPU_APPROVAL"]).read_bytes())
    if not approval["accepted"] or approval["binary_sha256"] != config["required_GPU_binary_sha256"]:
        raise ValueError("Unexpected approved GPU executable")
    job = os.environ["SLURM_JOB_ID"]
    entry = config["materials"][int(os.environ["SLURM_ARRAY_TASK_ID"])]
    model = config | entry.get("model", {})
    work = ROOT / "campaigns" / config["case"] / entry["case"] / f"job_{job}"
    work.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(__file__, work / "executed_driver.py")
    state = dict(stage="PAW_preflight", job=job, manifest_sha256=sha(manifest), property_admitted=False)
    save(work / "status.json", state)
    try:
        paw = work / "POTCAR"
        with tarfile.open(config["PAW_archive"], "r:gz") as raw, paw.open("wb") as output:
            for dataset in config["PAW_metadata"]:
                payload = raw.extractfile(dataset["species"] + "/POTCAR").read()
                if hashlib.sha256(payload).hexdigest() != dataset["sha256"]:
                    raise ValueError("PAW dataset hash differs")
                output.write(payload)
        if sha(paw) != config["expected_PAW_sha256"]:
            raise ValueError("Combined PAW differs from the audited path")
        completed = {}
        for record in model["records"]:
            label = record["folder"]
            state.update(stage="actual_GPU", current_call=label)
            save(work / "status.json", state)
            folder = package / entry.get("input_folder", "") / label
            leaf = work / label
            leaf.mkdir()
            for name in ("INCAR", "KPOINTS"):
                shutil.copyfile(folder / name, leaf / name)
            energy = run(leaf, folder / "POSCAR", paw)
            xml = (leaf / "vasprun.xml").read_bytes()
            outcar = (leaf / "OUTCAR").read_bytes()
            require_normal_gpu_termination(outcar, (leaf / "vasp.stdout").read_bytes())
            require_same_paw(xml, model["PAW_signature"])
            tree = ET.fromstring(xml)
            runtime = {value.attrib["name"]: value.text.strip() for value in tree.findall("parameters//i") if value.text}
            expected = dict(ENMAX=model["ENCUT_eV"], NELECT=model["NELECT"], IBRION=-1, NSW=0, ISYM=0, ISPIN=1)
            if any(float(runtime[key]) != value for key, value in expected.items()) or runtime["GGA"] != "PE":
                raise ValueError("Frozen Hamiltonian settings differ")
            require_actual_ediff(outcar, model["EDIFF_eV"], runtime["EDIFF"])
            mesh = list(map(int, tree.findtext("kpoints/generation/v[@name='divisions']").split()))
            if mesh != model["kmesh"] or unshifted_gamma_mesh((leaf / "KPOINTS").read_text()) != mesh:
                raise ValueError("Frozen k-point mesh differs")
            seed = read(folder / "POSCAR", format="vasp")
            actual = read(leaf / "vasprun.xml", format="vasp-xml")
            if (len(actual) != model["atoms"] or energy["ionic_steps"] != 1
                or actual.get_chemical_symbols() != seed.get_chemical_symbols()
                or not np.allclose(actual.cell, seed.cell, rtol=0, atol=1e-7)
                or np.max(find_mic(actual.positions - seed.positions, seed.cell, pbc=True)[1]) > 1e-6):
                raise ValueError("Frozen quantum geometry differs")
            completed[label] = dict(energy_eV=energy["energy_eV"], forces_eV_A=actual.get_forces().tolist(),
                                    XML_sha256=sha(leaf / "vasprun.xml"))
            save(work / "partial_result.json", completed)
        checks = comparison(model, completed) if model.get("rotations") else {
            "frozen_saddle_minus_initial_eV": completed["saddle"]["energy_eV"] - completed["initial"]["energy_eV"]
        }
        save(work / "result.json", dict(points=completed, comparisons=checks,
                                       requires_independent_raw_audit=True, property_admitted=False))
        state["stage"] = "closed_comparison_requires_independent_raw_audit"
        save(work / "status.json", state)
    except Exception as exc:
        state.update(stage="failed_requires_review", error=str(exc))
        save(work / "status.json", state)
        raise


if __name__ == "__main__":
    main()
