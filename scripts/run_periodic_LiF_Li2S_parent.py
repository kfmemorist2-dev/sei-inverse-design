"""Relax the audited neutral periodic LiF/Li2S parent on an allocated Slurm GPU."""

import hashlib
import json
import os
import shutil
import tarfile
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from ase.io import read
from pymatgen.io.vasp import Incar

from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from periodic_DFT_contract import assess_relaxed
from queue_dedicated_DFT_parity import charge_and_result
from run_bulk_pilot import run


PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]
PUBLIC = {"INCAR", "KPOINTS", "POSCAR", "CONTCAR", "OUTCAR", "OSZICAR", "vasprun.xml", "vasp.stdout",
          "GPU_backend.json", "completed.json", "input_text_encoding.json"}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def save(path, value):
    pending = path.with_suffix(".tmp")
    pending.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    pending.replace(path)


def main():
    manifest = (PACKAGE / "manifest.json").read_bytes()
    config = json.loads(manifest)
    job = os.environ["SLURM_JOB_ID"]
    if len(os.environ["CUDA_VISIBLE_DEVICES"].split(",")) != 1:
        raise ValueError("The parent pilot requires one allocated GPU")
    if sha(manifest) != os.environ["SEI_PERIODIC_PARENT_MANIFEST_SHA256"] or any(
        sha((PACKAGE / name).read_bytes()) != digest for name, digest in config["files"].items()
    ):
        raise ValueError("Frozen package changed")
    approved = json.loads(Path(os.environ["SEI_VASP_GPU_APPROVAL"]).read_bytes())
    if not approved["accepted"] or approved["binary_sha256"] != config["required_GPU_binary_sha256"]:
        raise ValueError("The approved GPU executable differs")
    work = ROOT / "campaigns" / config["case"] / ("job_" + job)
    work.mkdir(parents=True)
    state = dict(stage="starting", job=job, rows=[], parent_admitted=False, elastic_tensor_admitted=False)
    status = work / "status.json"
    paw = work / "POTCAR"
    try:
        with tarfile.open(config["PAW_archive"], "r:gz") as source:
            data = b"".join(source.extractfile(name + "/POTCAR").read() for name in config["PAW_order"])
        if sha(data) != config["PAW_sha256"]:
            raise ValueError("Actual combined PAW bytes differ from the audited frozen query")
        paw.write_bytes(data)
        position = PACKAGE / "POSCAR"
        initial_elements = read(position, format="vasp").get_chemical_symbols()
        template = Incar.from_file(PACKAGE / "INCAR")
        consecutive = 0
        for i in range(config["maximum_chunks"] + 1):
            static = consecutive >= 2
            if i == config["maximum_chunks"] and not static:
                state["stage"] = "needs_more_relaxation"
                break
            name = "final_static" if static else f"relax_{i + 1:02d}"
            leaf = work / name
            leaf.mkdir()
            settings = Incar(template)
            settings.update(IBRION=-1, NSW=0, ISIF=2) if static else settings.update(config["relaxation_settings"])
            settings.write_file(leaf / "INCAR")
            shutil.copyfile(PACKAGE / "KPOINTS", leaf / "KPOINTS")
            state.update(stage="actual_GPU_" + name)
            save(status, state)
            run(leaf, position, paw)
            xml = (leaf / "vasprun.xml").read_bytes()
            require_same_paw(xml, config["PAW_signature"])
            require_normal_gpu_termination((leaf / "OUTCAR").read_bytes(), (leaf / "vasp.stdout").read_bytes())
            result = charge_and_result(leaf)
            atoms = read(leaf / "vasprun.xml", format="vasp-xml")
            if result["charge_e"] != 0 or result["NELECT"] != 232 or atoms.get_chemical_symbols() != initial_elements:
                raise ValueError("Actual model changed electron count or atom order")
            result["stress_VASP_compressive_GPa"] = .1 * result["stress_VASP_kbar"]
            gate = assess_relaxed(result, config["thresholds"])
            position = leaf / "CONTCAR"
            state["rows"].append(dict(point=name, energy_eV=result["energy_eV"], **gate,
                                      XML_sha256=sha(xml), CONTCAR_sha256=sha(position.read_bytes())))
            consecutive = (consecutive + 1) if gate["accepted"] else 0
            if static:
                state["stage"] = "closed_requires_raw_audit" if gate["accepted"] else "final_static_gate_failed"
                break
            save(status, state)
    except Exception as error:
        state.update(stage="failed_requires_review", error=str(error))
        raise
    finally:
        save(status, state)
        pending = work / "public_raw.zip.tmp"
        with ZipFile(pending, "x", ZIP_DEFLATED) as archive:
            archive.write(status, status.name)
            for name in ["manifest.json", *config["files"]]:
                archive.write(PACKAGE / name, "package/" + name)
            for path in sorted(work.glob("*/*")):
                if path.name in PUBLIC:
                    archive.write(path, path.relative_to(work).as_posix())
        bundle = work / "public_raw.zip"
        pending.replace(bundle)
        save(work / "archive_receipt.json", dict(bytes=bundle.stat().st_size, sha256=sha(bundle.read_bytes())))


if __name__ == "__main__":
    main()
