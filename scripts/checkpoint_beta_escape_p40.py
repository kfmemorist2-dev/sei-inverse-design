"""Archive only completed calls of the live P40 β-Li3N escape array."""

import hashlib
import json
import os
import subprocess
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


ROOT = Path.home() / "sei_inverse_design"
CASE = "beta_Li3N_negative_direction_escape_GPU_v1_P40"
ARRAY = 498
PUBLIC = ("POSCAR", "CONTCAR", "INCAR", "KPOINTS", "OUTCAR", "OSZICAR", "vasprun.xml", "vasp.stdout",
          "GPU_backend.json", "completed.json", "input_text_encoding.json")


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def main():
    package = ROOT / "deployment" / CASE
    manifest = (package / "manifest.json").read_bytes()
    cfg = json.loads(manifest)
    evidence = []
    snapshot = ROOT / "bundles" / CASE / "live_498_20261124"
    snapshot.mkdir(parents=True, exist_ok=False)
    for entry in cfg["materials"]:
        index = entry["index"]
        state = subprocess.check_output(["scontrol", "show", "job", "-o", f"{ARRAY}_{index}"], text=True).strip()
        values = dict(token.split("=", 1) for token in state.split() if "=" in token)
        if (values["ArrayJobId"], values["ArrayTaskId"], values["JobState"]) != (str(ARRAY), str(index), "RUNNING"):
            raise ValueError("Expected an active array child")
        job = int(values["JobId"])
        evidence.append(state)
        work = ROOT / "campaigns" / CASE / entry["case"] / f"job_{job}"
        status = (work / "status.json").read_bytes()
        stages = (work / "partial_result.json").read_bytes()
        rows = json.loads(stages)
        if len(rows) < 2 or any(row["label"] == "final_static" for row in rows):
            raise ValueError("Expected two or more closed relaxation chunks in an ongoing branch")
        bundle = snapshot / f"job{job}.zip"
        pending = bundle.with_suffix(".zip.partial")
        with ZipFile(pending, "x", ZIP_DEFLATED) as archive:
            archive.writestr((work / "status.json").relative_to(ROOT).as_posix(), status)
            archive.writestr((work / "partial_result.json").relative_to(ROOT).as_posix(), stages)
            archive.write(work / "executed_driver.py", (work / "executed_driver.py").relative_to(ROOT))
            archive.writestr((package / "manifest.json").relative_to(ROOT).as_posix(), manifest)
            for name, frozen in cfg["files"].items():
                p = package / name
                raw = p.read_bytes()
                if sha(raw) != frozen:
                    raise ValueError(f"Frozen package changed: {name}")
                archive.writestr(p.relative_to(ROOT).as_posix(), raw)
            for row in rows:
                point = work / row["label"]
                for name in PUBLIC:
                    p = point / name
                    raw = p.read_bytes()
                    key = {"vasprun.xml": "XML_sha256", "CONTCAR": "CONTCAR_sha256"}.get(name)
                    if key and sha(raw) != row[key]:
                        raise ValueError(f"Closed call changed: {p}")
                    archive.writestr(p.relative_to(ROOT).as_posix(), raw)
        os.replace(pending, bundle)
        receipt = dict(source_job=job, array_job=ARRAY, index=index, material_id=entry["material_id"],
                       worker_exit_code=None, scientific_admission=False, live_checkpoint=True,
                       bytes=bundle.stat().st_size, sha256=sha(bundle.read_bytes()))
        bundle.with_suffix(".json").write_text(json.dumps(receipt, indent=2) + "\n")
    (snapshot / "p40_498_scontrol_live.txt").write_text("\n".join(evidence) + "\n")


if __name__ == "__main__":
    main()
