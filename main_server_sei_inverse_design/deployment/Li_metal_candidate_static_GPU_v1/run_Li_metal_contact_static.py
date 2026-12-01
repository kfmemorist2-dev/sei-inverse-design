"""Run neutral matched slab triplets on the approved periodic GPU backend."""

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

from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from run_bulk_pilot import run
from vasp_runtime_precision_contract import require_actual_ediff


def sha(data):
    return hashlib.sha256(data).hexdigest()


def save(path, data):
    pending = path.with_suffix(".tmp")
    pending.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    pending.replace(path)


def main():
    pkg = Path(__file__).resolve().parent
    root = pkg.parents[1]
    manifest = (pkg / "manifest.json").read_bytes()
    cfg = json.loads(manifest)
    if not os.environ.get("CUDA_VISIBLE_DEVICES") or os.environ.get("SLURM_NTASKS") != "1":
        raise ValueError("Expected one Slurm GPU and one MPI rank")
    approved = json.loads(Path(os.environ["SEI_VASP_GPU_APPROVAL"]).read_bytes())
    assert approved["accepted"] and approved["binary_sha256"] == cfg["required_GPU_binary_sha256"]
    assert all(sha((pkg / name).read_bytes()) == digest for name, digest in cfg["files"].items())
    index, job = (int(os.environ[f"SLURM_{key}"]) for key in ("ARRAY_TASK_ID", "JOB_ID"))
    entry = cfg["materials"][index]
    work = root / "campaigns" / cfg["case"] / entry["case"] / f"job_{job}"
    work.mkdir(parents=True)
    shutil.copyfile(__file__, work / "executed_driver.py")
    points = {}
    with tarfile.open(cfg["PAW_archive"], "r:gz") as licensed:
        for part in entry["points"]:
            name = part["role"]
            source = pkg / entry["case"] / name
            target = work / name
            target.mkdir()
            for filename in ("INCAR", "KPOINTS"):
                shutil.copyfile(source / filename, target / filename)
            paw = []
            for item in part["PAW"]:
                raw = licensed.extractfile(item["species"] + "/POTCAR").read()
                assert sha(raw) == item["sha256"]
                paw.append(raw)
            potcar = target / "POTCAR"
            potcar.write_bytes(b"".join(paw))
            save(work / "status.json", dict(stage="actual_GPU", part=name, job=job, manifest_sha256=sha(manifest)))
            result = run(target, source / "POSCAR", potcar)
            xml = (target / "vasprun.xml").read_bytes()
            outcar = (target / "OUTCAR").read_bytes()
            require_normal_gpu_termination(outcar, (target / "vasp.stdout").read_bytes())
            require_same_paw(xml, part["signature"])
            tree = ET.fromstring(xml)
            parameter = lambda key: tree.findtext(f"parameters//i[@name='{key}']")
            for key, value in dict(NELECT=part["NELECT"], ENMAX=cfg["ENCUT_eV"], NSW=0,
                                   IBRION=-1, IDIPOL=3, ISPIN=1, ISMEAR=0).items():
                assert float(parameter(key)) == value
            assert parameter("LDIPOL").strip().upper() in {"T", "TRUE", ".TRUE."}
            require_actual_ediff(outcar, cfg["EDIFF_eV"], parameter("EDIFF"))
            assert list(map(int, tree.findtext("kpoints/generation/v[@name='divisions']").split())) == entry["kmesh"]
            assert result["ionic_steps"] == 1 and result["electronic_converged"]
            seed = read(source / "POSCAR", format="vasp")
            actual = read(target / "vasprun.xml", format="vasp-xml")
            assert seed.get_chemical_symbols() == actual.get_chemical_symbols()
            assert np.allclose(seed.cell, actual.cell, atol=1e-7, rtol=0)
            assert find_mic(actual.positions - seed.positions, seed.cell, pbc=True)[1].max() < 1e-6
            energy = tree.findtext("calculation/energy/i[@name='e_0_energy']")
            points[name] = dict(energy_eV=float(energy), XML_sha256=sha(xml), force_max_eV_A=result["max_force_eV_A"])
            save(work / "partial_result.json", points)
    assert set(points) == {"combined", "substrate", "film"}
    work_ev = points["substrate"]["energy_eV"] + points["film"]["energy_eV"] - points["combined"]["energy_eV"]
    save(work / "result.json", dict(
        points=points, work_of_rigid_separation_eV=work_ev,
        work_of_rigid_separation_J_m2=work_ev * 16.02176634 / entry["area_A2"],
        requires_independent_raw_audit=True, contact_stability_admitted=False))
    save(work / "status.json", dict(stage="closed_requires_independent_raw_audit", job=job, manifest_sha256=sha(manifest)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
