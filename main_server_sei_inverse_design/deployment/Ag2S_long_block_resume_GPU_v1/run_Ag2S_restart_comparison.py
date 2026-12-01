"""Compare retained versus reset ionic-optimizer history in a Slurm GPU allocation."""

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
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from run_bulk_pilot import run
from vasp_runtime_precision_contract import require_actual_ediff

ROOT = Path("<MAIN_SERVER_ROOT>/sei_inverse_design")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    temporary = path.with_suffix(".partial")
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")
    temporary.replace(path)


def main():
    require_GPU_environment(os.environ)
    package = Path(__file__).resolve().parent
    manifest = package / "manifest.json"
    cfg = json.loads(manifest.read_bytes())
    for name, digest in cfg["files"].items():
        if sha(package / name) != digest:
            raise ValueError(f"Frozen input changed: {name}")
    if len(os.environ["CUDA_VISIBLE_DEVICES"].split(",")) != 1 or os.environ["SLURM_NTASKS"] != "1":
        raise ValueError("Expected one allocated GPU and MPI rank")
    approved = json.loads(Path(os.environ["SEI_VASP_GPU_APPROVAL"]).read_bytes())
    if not approved["accepted"] or approved["binary_sha256"] != cfg["required_GPU_binary_sha256"]:
        raise ValueError("Approved VASP binary differs from original calculation")
    entry = cfg["materials"][int(os.environ["SLURM_ARRAY_TASK_ID"])]
    job = os.environ["SLURM_JOB_ID"]
    folder = package / entry["case"]
    work = ROOT / "campaigns" / cfg["case"] / entry["case"] / f"job_{job}"
    work.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(__file__, work / "executed_driver.py")
    state = dict(stage="preflight", job=job, material_id=entry["material_id"],
                 package_manifest_sha256=sha(manifest), property_admitted=False)
    save(work / "status.json", state)
    paw = work / "POTCAR"
    with tarfile.open(cfg["PAW_archive"], "r:gz") as source, paw.open("wb") as output:
        for dataset in entry["PAW_metadata"]:
            data = source.extractfile(dataset["species"] + "/POTCAR").read()
            if hashlib.sha256(data).hexdigest() != dataset["sha256"]:
                raise ValueError("Original PAW bytes differ")
            output.write(data)

    template = Incar.from_file(folder / "INCAR")
    seed = folder / "POSCAR"
    species = read(seed, format="vasp").get_chemical_symbols()
    if len(entry["species_order"]) != len(entry["PAW_metadata"]):
        raise ValueError("Species and PAW metadata lengths differ")
    signature = [
        dict(element=element, atomspertype=species.count(element), valence=dataset["ZVAL"],
             pseudopotential=dataset["TITEL"])
        for element, dataset in zip(entry["species_order"], entry["PAW_metadata"])
    ]
    records = {}

    def point(label, position, nsw):
        leaf = work / label
        leaf.mkdir()
        inc = Incar(dict(template))
        inc.update(NSW=nsw, IBRION=2 if nsw else -1, ISIF=3 if nsw else 2)
        inc.write_file(leaf / "INCAR")
        shutil.copyfile(folder / "KPOINTS", leaf / "KPOINTS")
        state.update(stage="actual_GPU", current_call=label)
        save(work / "status.json", state)
        values = run(leaf, position, paw)
        xml = (leaf / "vasprun.xml").read_bytes()
        outcar = (leaf / "OUTCAR").read_bytes()
        require_normal_gpu_termination(outcar, (leaf / "vasp.stdout").read_bytes())
        require_same_paw(xml, signature)
        tree = ET.fromstring(xml)
        params = {n.attrib["name"]: n.text.strip() for n in tree.findall("parameters//i") if n.text}
        expected = dict(NSW=nsw, IBRION=inc["IBRION"], ISIF=inc["ISIF"], ENMAX=inc["ENCUT"],
                        NELECT=inc["NELECT"], ISYM=inc["ISYM"], ISPIN=inc["ISPIN"],
                        EDIFFG=inc["EDIFFG"], POTIM=inc["POTIM"], NELM=inc["NELM"],
                        ISMEAR=inc["ISMEAR"], SIGMA=inc["SIGMA"])
        if any(float(params[key]) != value for key, value in expected.items()) or params["GGA"] != "PE":
            raise ValueError("Raw runtime settings differ from the matched protocol")
        require_actual_ediff(outcar, inc["EDIFF"], params["EDIFF"])
        mesh = unshifted_gamma_mesh((leaf / "KPOINTS").read_text())
        if mesh != entry["kmesh"] or mesh != list(map(int, tree.findtext("kpoints/generation/v[@name='divisions']").split())):
            raise ValueError("Actual k-point mesh differs")
        output = leaf / "CONTCAR"
        actual = read(leaf / "vasprun.xml", format="vasp-xml")
        contcar = read(output, format="vasp")
        comparison = [contcar] if nsw else [contcar, read(position, format="vasp")]
        for geometry in comparison:
            if (actual.get_chemical_symbols() != species or geometry.get_chemical_symbols() != species
                or not np.allclose(actual.cell, geometry.cell, rtol=0, atol=1e-6)
                or max(find_mic(actual.positions - geometry.positions, actual.cell, pbc=True)[1]) > 1e-5):
                raise ValueError("Terminal raw geometry identity differs")
        if not 1 <= values["ionic_steps"] <= max(1, nsw):
            raise ValueError("Actual relaxation exceeds the bounded step budget")
        records[label] = dict(**values, max_stress_component_GPa=float(np.abs(values["stress_GPa"]).max()),
                              XML_sha256=sha(leaf / "vasprun.xml"), CONTCAR_sha256=sha(output),
                              input_geometry_sha256=sha(position), nominal_NSW=nsw)
        save(work / "partial_result.json", records)
        return output

    try:
        assert sha(seed) == entry["restart_from"]["seed_sha256"]
        position = seed
        consecutive = 0
        for step in (1, 2):
            label = f"continuous_{step:02d}"
            position = point(label, position, 16)
            row = records[label]
            passed = row["max_force_eV_A"] <= .005 and row["max_stress_component_GPa"] <= .05
            consecutive = consecutive + 1 if passed else 0
        point("final_static", position, 0)
        final = records["final_static"]
        force_stress_gate = (consecutive == 2 and final["max_force_eV_A"] <= .005
                             and final["max_stress_component_GPa"] <= .05)
        save(work / "result.json", dict(records=records, restart_from=entry["restart_from"],
             force_stress_gate=force_stress_gate, requires_independent_raw_audit=True, property_admitted=False))
        state.update(stage="closed_long_block_requires_independent_raw_audit")
        save(work / "status.json", state)
    except Exception as exc:
        state.update(stage="failed_requires_review", error=str(exc))
        save(work / "status.json", state)
        raise


if __name__ == "__main__":
    main()
