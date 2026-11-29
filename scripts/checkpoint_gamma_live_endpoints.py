"""Capture immutable parts of two active gamma-Li3PO4 GPU trajectories."""

import hashlib
import json
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


JOBS = {
    197070: ("gamma_Li3PO4_endpoint_node_fail_recovery_20261118", "restart_POSCAR"),
    200048: ("gamma_Li3PO4_second_vacancy_GPU_v1", "initial_seed_POSCAR"),
}
PUBLIC = ("POSCAR", "CONTCAR", "INCAR", "KPOINTS", "OUTCAR", "OSZICAR", "vasprun.xml",
          "vasp.stdout", "completed.json", "GPU_backend.json", "MPI_transport.json",
          "rank_gpu_binding_0.json", "rank_gpu_binding_1.json")


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def capture(root, dest, job, case, seed):
    record = subprocess.check_output(["scontrol", "show", "job", "-o", str(job)], text=True)
    if " JobState=RUNNING " not in record or "TresPerNode=gres:gpu:2" not in record:
        raise ValueError(f"Expected a running dual-GPU allocation: {job}")
    work = root / "campaigns" / case / f"job_{job}"
    pkg = root / "deployment" / case
    state = json.loads((work / "status.json").read_bytes())
    payload = (work / "partial_result.json").read_bytes()
    points = json.loads(payload)
    if not points or any(not re.fullmatch(r"relax_chunk_\d+", label) for label in points):
        raise ValueError("Source progressed outside the closure snapshot scope")
    target = dest / f"gamma_Li3PO4_live_{job}.zip"
    manifest = (pkg / "manifest.json").read_bytes()
    if sha(manifest) != state["package_manifest_sha256"]:
        raise ValueError("Manifest differs from live worker")
    cfg = json.loads(manifest)
    with ZipFile(target, "x", ZIP_DEFLATED) as archive:
        archive.writestr("Slurm.txt", record)
        archive.writestr("status.json", json.dumps(state))
        archive.writestr("partial_result.json", payload)
        archive.writestr("manifest.json", manifest)
        archive.write(work / "provenance.json", "provenance.json")
        archive.write(work / "executed_driver.py", "executed_driver.py")
        for name in (seed, "perfect_reference_POSCAR"):
            raw = (pkg / name).read_bytes()
            if sha(raw) != cfg["files"][name]:
                raise ValueError(f"Frozen geometry changed: {name}")
            archive.writestr(name, raw)
        for label, point in points.items():
            for name in PUBLIC:
                raw = (work / label / name).read_bytes()
                if name == "vasprun.xml" and sha(raw) != point["XML_sha256"]:
                    raise ValueError(f"Closed point mutated: {label}")
                archive.writestr(f"{label}/{name}", raw)
    return dict(job=job, case=case, seed=seed, archive=target.name, sha256=sha(target.read_bytes()))


if __name__ == "__main__":
    root = Path.home() / "sei_inverse_design"
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    directory = root / "bundles" / "gamma_live_endpoints" / stamp
    directory.mkdir(parents=True)
    inventory = [capture(root, directory, job, *config) for job, config in JOBS.items()]
    (directory / "gamma_live_inventory.json").write_text(json.dumps(inventory, indent=2) + "\n")
    print(directory.relative_to(root))
