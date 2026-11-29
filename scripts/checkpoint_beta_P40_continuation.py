"""Capture closed calls of the live P40 beta-Li3N timeout continuation."""

import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


ROOT = Path.home() / "sei_inverse_design"
CASE = "beta_Li3N_negative_direction_escape_GPU_v1_P40_timeout_resume"
PUBLIC = ("POSCAR", "CONTCAR", "INCAR", "KPOINTS", "OUTCAR", "OSZICAR", "vasprun.xml",
          "vasp.stdout", "GPU_backend.json", "input_text_encoding.json", "completed.json")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def capture():
    package = ROOT / "deployment" / CASE
    manifest = (package / "manifest.json").read_bytes()
    cfg = json.loads(manifest)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    folder = ROOT / "bundles" / CASE / stamp
    folder.mkdir(parents=True)
    rows = []
    for job, index in ((505, 0), (504, 1)):
        scheduler = subprocess.check_output(["scontrol", "show", "job", "-o", str(job)], text=True)
        if " JobState=RUNNING " not in scheduler or " ArrayJobId=504 " not in scheduler:
            raise ValueError("Expected currently running array member")
        row = cfg["materials"][index]
        work = ROOT / "campaigns" / CASE / row["case"] / f"job_{job}"
        status = (work / "status.json").read_bytes()
        assert json.loads(status)["package_manifest_sha256"] == sha(manifest)
        source = (work / "partial_result.json").read_bytes()
        points = json.loads(source)
        assert len(points) >= 6
        name = f"beta_P40_continue_{job}_{stamp}.zip"
        dest = folder / name
        with ZipFile(dest, "x", ZIP_DEFLATED) as z:
            z.writestr("Slurm.txt", scheduler)
            z.writestr("manifest.json", manifest)
            z.writestr("status.json", status)
            z.writestr("partial_result.json", source)
            driver = (work / "executed_driver.py").read_bytes()
            assert sha(driver) == cfg["files"]["run_endpoint.py"]
            z.writestr("executed_driver.py", driver)
            for path, digest in cfg["files"].items():
                payload = (package / path).read_bytes()
                assert sha(payload) == digest
                z.writestr("inputs/" + path, payload)
            for i, point in enumerate(points, 7):
                label = point["label"]
                assert label == f"relax_chunk_{i:02d}" and point["electronic_converged"]
                for f in PUBLIC:
                    payload = (work / label / f).read_bytes()
                    key = {"vasprun.xml": "XML_sha256", "CONTCAR": "CONTCAR_sha256"}.get(f)
                    if key is not None:
                        assert sha(payload) == point[key]
                    z.writestr(label + "/" + f, payload)
        rows.append(dict(job=job, branch=row["case"], archive=name, bytes=dest.stat().st_size,
                         sha256=sha(dest.read_bytes()), chunks=[p["label"] for p in points]))
    (folder / "beta_P40_continue_inventory.json").write_text(
        json.dumps(rows, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(folder)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    capture()
