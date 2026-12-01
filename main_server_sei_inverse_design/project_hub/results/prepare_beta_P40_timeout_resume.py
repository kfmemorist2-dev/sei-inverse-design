"""Resume the two timed-out beta-Li3N branches from their last closed geometry."""

import hashlib
import json
import shutil
import subprocess
from pathlib import Path


ROOT = Path.home() / "sei_inverse_design"
OLD = "beta_Li3N_negative_direction_escape_GPU_v1_P40"
NEW = OLD + "_timeout_resume"
WORKERS = {"negative_escape": 499, "positive_escape": 498}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    queue = subprocess.check_output(["squeue", "-h", "-o", "%i"], text=True).splitlines()
    if any(row.split("_")[0] in ("498", "499") for row in queue):
        raise ValueError("Source jobs are still active")
    source = ROOT / "deployment" / OLD
    target = ROOT / "deployment" / NEW
    cfg = json.loads((source / "manifest.json").read_bytes())
    for name, digest in cfg["files"].items():
        if sha(source / name) != digest:
            raise ValueError(f"Original package changed: {name}")
    target.mkdir()
    for name in cfg["files"]:
        path = target / name
        path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / name, path)
    recovery = []
    for entry in cfg["materials"]:
        case = entry["case"]
        job = WORKERS[case]
        status = ROOT / "campaigns" / OLD / case / f"job_{job}"
        log = ROOT / "logs" / f"beta_escape_P40_498_{entry['index']}.log"
        evidence = log.read_text(errors="replace")
        if f"JOB {job} " not in evidence or "DUE TO TIME LIMIT" not in evidence:
            raise ValueError(f"Missing time limit proof for {job}")
        state = json.loads((status / "status.json").read_bytes())
        if state["package_manifest_sha256"] != sha(source / "manifest.json"):
            raise ValueError("Original run used a different manifest")
        rows = json.loads((status / "partial_result.json").read_bytes())
        last = rows[-1]
        if len(rows) != 6 or last["label"] != "relax_chunk_06" or state["current_call"] != "relax_chunk_07":
            raise ValueError("Unexpected last closed chunk")
        closed = status / last["label"]
        if sha(closed / "CONTCAR") != last["CONTCAR_sha256"] or sha(closed / "vasprun.xml") != last["XML_sha256"]:
            raise ValueError("Checkpoint integrity failure")
        backend = json.loads((closed / "GPU_backend.json").read_bytes())
        if "GPU_KERNEL_EXECUTED" not in backend["openacc_probe"] or int(backend["Slurm_job_id"]) != job:
            raise ValueError("Missing source GPU kernel evidence")
        restart = target / case / "restart_POSCAR"
        shutil.copyfile(closed / "CONTCAR", restart)
        shutil.copyfile(status / "partial_result.json", target / case / "prior_closed.json")
        (target / case / "walltime_proof.txt").write_text(evidence)
        entry["restart"] = dict(source_job=job, source_array=498, prior_manifest_sha256=sha(source / "manifest.json"),
                                last_closed=6, last_force_eV_A=last["max_force_eV_A"],
                                source_XML_sha256=last["XML_sha256"], geometry_sha256=sha(restart))
        recovery.append(dict(case=case, **entry["restart"]))
    driver = (source / "run_endpoint.py").read_text()
    old = '        position = folder / "POSCAR"\n        consecutive = 0\n        for index in range(1, config["maximum_chunks"] + 1):'
    new = '''        position = folder / "restart_POSCAR"
        restart = entry["restart"]
        consecutive = 0
        state["restart"] = restart
        for index in range(restart["last_closed"] + 1, config["maximum_chunks"] + 1):'''
    if driver.count(old) != 1:
        raise ValueError("Unexpected driver layout")
    driver = driver.replace(old, new)
    compile(driver, "run_endpoint.py", "exec")
    (target / "run_endpoint.py").write_text(driver)
    script = (source / "run.sbatch").read_text().replace(OLD, NEW).replace("24:00:00", "48:00:00")
    script = script.replace("beta_escape_P40_%A", "beta_escape_P40_resume_%A")
    (target / "run.sbatch").write_text(script)
    cfg["case"] = NEW
    cfg["files"] = {p.relative_to(target).as_posix(): sha(p) for p in target.rglob("*") if p.is_file()}
    cfg["restart_source_case"] = OLD
    (target / "manifest.json").write_text(json.dumps(cfg, indent=2) + "\n")
    print(json.dumps(dict(package=str(target), manifest_sha256=sha(target / "manifest.json"), recovery=recovery)))


if __name__ == "__main__":
    main()
