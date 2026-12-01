"""Run frozen Cu spin starts in one Slurm allocation and keep each raw result."""
import hashlib
import json
import os
import shutil
import tarfile
import xml.etree.ElementTree as ET
from pathlib import Path

from ase.io import read

from crystal_level1_contract import require_GPU_environment
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from run_bulk_pilot import run

ROOT = Path("<MAIN_SERVER_ROOT>/sei_inverse_design")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, value):
    staged = path.with_suffix(".json.partial")
    staged.write_text(json.dumps(value, indent=2, allow_nan=False))
    staged.replace(path)


def main():
    require_GPU_environment(os.environ)
    package = Path(__file__).resolve().parent
    manifest = package / "manifest.json"
    config = json.loads(manifest.read_bytes())
    for name, digest in config["files"].items():
        if sha(package / name) != digest:
            raise ValueError(f"Frozen file changed: {name}")
    approval = json.loads(Path(os.environ["SEI_VASP_GPU_APPROVAL"]).read_bytes())
    if approval["binary_sha256"] != config["required_GPU_binary_sha256"]:
        raise ValueError("GPU binary differs from the frozen protocol")
    entry = config["materials"][int(os.environ["SLURM_ARRAY_TASK_ID"])]
    job = os.environ["SLURM_JOB_ID"]
    work = ROOT / "campaigns" / package.name / entry["case"] / f"job_{job}"
    work.mkdir(parents=True)
    shutil.copy2(__file__, work / "executed_driver.py")
    status = dict(job=job, source=entry, package_manifest_sha256=sha(manifest),
                  scientific_admission=False, stage="PAW_preflight")
    save(work / "status.json", status)
    paw = work / "POTCAR"
    with tarfile.open(config["PAW_archive"], "r:gz") as archive, paw.open("wb") as handle:
        for dataset in entry["PAW_metadata"]:
            raw = archive.extractfile(dataset["species"] + "/POTCAR").read()
            if hashlib.sha256(raw).hexdigest() != dataset["sha256"]:
                raise ValueError("Private PAW bytes differ")
            handle.write(raw)
    poscar = package / entry["case"] / "POSCAR"
    elements = read(poscar, format="vasp").get_chemical_symbols()
    signature = [
        dict(atomspertype=elements.count(element), element=element,
             valence=dataset["ZVAL"], pseudopotential=dataset["TITEL"])
        for element, dataset in zip(entry["species_order"], entry["PAW_metadata"])
    ]
    results = {}
    for label, moments in entry["probes"].items():
        folder = work / label
        folder.mkdir()
        settings = dict(SYSTEM=entry["case"] + "_" + label, ENCUT=config["ENCUT_eV"],
                        EDIFF=config["EDIFF_eV"], PREC="Accurate", LREAL=".FALSE.",
                        ADDGRID=".TRUE.", LASPH=".TRUE.", GGA="PE", ISPIN=1 if moments is None else 2,
                        ISMEAR=0, SIGMA=.05, ISYM=-1, NELECT=entry["NELECT"], NELM=180,
                        ALGO="Normal", IBRION=-1, NSW=0, ISIF=2, LORBIT=11, ISTART=0,
                        ICHARG=2, LWAVE=".FALSE.", LCHARG=".FALSE.", NCORE=1, KPAR=1)
        if moments is not None:
            if len(moments) != len(elements):
                raise ValueError("MAGMOM length differs from POSCAR")
            settings["MAGMOM"] = " ".join(map(str, moments))
        (folder / "INCAR").write_text("".join(f"{key} = {value}\n" for key, value in settings.items()))
        mesh = " ".join(map(str, entry["kmesh"]))
        (folder / "KPOINTS").write_text(f"Matched Cu spin probe\n0\nGamma\n{mesh}\n0 0 0\n")
        status.update(stage="actual_GPU", probe=label)
        save(work / "status.json", status)
        try:
            data = run(folder, poscar, paw)
            xml = (folder / "vasprun.xml").read_bytes()
            require_same_paw(xml, signature)
            require_normal_gpu_termination((folder / "OUTCAR").read_bytes(), (folder / "vasp.stdout").read_bytes())
            parameters = ET.fromstring(xml).find("parameters")
            if int(parameters.find(".//i[@name='ISPIN']").text) != settings["ISPIN"]:
                raise ValueError("Actual spin channel differs")
            if float(parameters.find(".//i[@name='NELECT']").text) != entry["NELECT"] or data["ionic_steps"] != 1:
                raise ValueError("Actual static model differs")
            results[label] = dict(closed=True, XML_sha256=hashlib.sha256(xml).hexdigest(), **data)
        except Exception as exc:
            results[label] = dict(closed=False, error=str(exc))
        save(work / "partial_result.json", results)
    passed = all(row["closed"] for row in results.values())
    status.update(stage="closed_requires_independent_raw_audit" if passed else "incomplete_requires_review")
    save(work / "status.json", status)
    if not passed:
        raise RuntimeError("At least one spin probe did not close")


if __name__ == "__main__":
    main()
