"""Snapshot the first and last six closed CuF2 relaxation chunks on the main cluster."""

import hashlib
import json
import math
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


ROOT = Path.home() / "sei_inverse_design"
CAMPAIGN = "sei_missing_parent_and_Cu_relax_20261117"
TASKS = ROOT / "campaigns/sei_continuous_GPU_20261116"
IDS = {197052, 199921, 200129, 200130, 200186, 200051}
PUBLIC = ("POSCAR", "CONTCAR", "INCAR", "KPOINTS", "OUTCAR", "OSZICAR",
          "vasprun.xml", "vasp.stdout", "GPU_backend.json", "completed.json")


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def measure(row):
    stress = max(abs(x) for component in row["stress_GPa"] for x in component)
    force = row["max_force_eV_A"]
    if not math.isfinite(force) or not math.isfinite(stress):
        raise ValueError("Nonfinite force or stress")
    return dict(chunk=row["label"], energy_eV=row["energy_eV"], force_eV_A=force,
                stress_GPa=stress, cutoff_eV=row["ENCUT_eV"], kmesh=row["kmesh"],
                instantaneous_parent_gate=force <= .005 and stress <= .05)


def main():
    ids = {int(job) for job in sys.argv[1:]} or IDS
    utc = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    dest = ROOT / "bundles" / CAMPAIGN / ("live_" + utc)
    dest.mkdir(parents=True)
    rows = []
    for claim in sorted(TASKS.glob(CAMPAIGN + "_*/status.json")):
        claim_bytes = claim.read_bytes()
        record = json.loads(claim_bytes)
        worker = int(record["worker_job"])
        if worker not in ids:
            continue
        scheduler = subprocess.check_output(["scontrol", "show", "job", "-o", str(worker)],
                                            text=True)
        if " JobState=RUNNING " not in scheduler:
            raise ValueError(f"Expected live worker {worker}")
        task = record["task"]
        work = ROOT / "campaigns" / CAMPAIGN / task["material"] / f"job_{worker}"
        input_root = ROOT / "deployment" / CAMPAIGN
        manifest = (input_root / "manifest.json").read_bytes()
        frozen = (work / "frozen_manifest.json").read_bytes()
        if sha(manifest) != task["manifest_sha256"] or json.loads(frozen) != json.loads(manifest):
            raise ValueError(f"Frozen manifest changed for {worker}")
        summary = (work / "partial_result.json").read_bytes()
        relax = [p for p in json.loads(summary)["points"] if p["label"].startswith("relax_chunk_")]
        if len(relax) < 2:
            raise ValueError(f"Two closed chunks required for {worker}")
        target = dest / f"CuF2_live_job{worker}.zip"
        pending = target.with_suffix(".partial")
        material = json.loads(manifest)["materials"][task["index"]]
        with ZipFile(pending, "x", ZIP_DEFLATED) as archive:
            archive.writestr("slurm.txt", scheduler)
            archive.writestr("continuous_claim.json", claim_bytes)
            archive.writestr("package_manifest.json", manifest)
            archive.writestr("frozen_manifest.json", frozen)
            archive.writestr("partial_result.json", summary)
            archive.write(work / "executed_driver.py", "executed_driver.py")
            archive.write(work / "status.json", "live_status.json")
            original = input_root / material["POSCAR"]
            archive.write(original, "frozen_input_POSCAR")
            if sha(original.read_bytes()) != json.loads(manifest)["files"][material["POSCAR"]]:
                raise ValueError(f"Frozen input structure changed for {worker}")
            selected = [relax[0], *relax[max(1, len(relax) - 6):]]
            for point in selected:
                label = point["label"]
                for filename in PUBLIC:
                    payload = (work / label / filename).read_bytes()
                    key = {"vasprun.xml": "XML_sha256", "CONTCAR": "CONTCAR_sha256"}.get(filename)
                    if key and sha(payload) != point[key]:
                        raise ValueError(f"Closed file changed for {worker}: {label}/{filename}")
                    if filename == "GPU_backend.json":
                        backend = json.loads(payload)
                        if (int(backend["Slurm_job_id"]) != worker
                                or not backend["CUDA_VISIBLE_DEVICES"]
                                or backend["CPU_fallback_allowed"]):
                            raise ValueError(f"GPU evidence mismatch for {worker}")
                    archive.writestr(f"{label}/{filename}", payload)
        pending.replace(target)
        rows.append(dict(worker_job=worker, candidate=task["material"], node=record["node"],
                         source_CIF=material["source_CIF"], source_CIF_sha256=material["source_CIF_sha256"],
                         closed_relaxation_calls=len(relax), sampled_chunks=[measure(point) for point in selected], first=measure(relax[0]),
                         latest=measure(relax[-1]), archive=target.name, bytes=target.stat().st_size,
                         sha256=sha(target.read_bytes())))
    if {row["worker_job"] for row in rows} != ids or len(rows) != len(ids):
        raise ValueError("Incomplete live worker checkpoint")
    (dest / "CuF2_live_main_checkpoint.json").write_text(json.dumps(
        dict(utc=utc, scope="Closed partial relaxations; property admission pending final static.",
             parent_force_gate_eV_A=.005, parent_stress_component_gate_GPa=.05, workers=rows),
        indent=2, allow_nan=False) + "\n")
    print(dest.relative_to(ROOT))


if __name__ == "__main__":
    main()
