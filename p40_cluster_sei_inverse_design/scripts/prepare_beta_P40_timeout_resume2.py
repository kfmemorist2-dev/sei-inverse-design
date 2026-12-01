"""Resume P40 beta-Li3N positive/negative escape branches from audited relax_chunk_16/CONTCAR."""

import hashlib
import json
import shutil
import subprocess
from pathlib import Path


ROOT = Path.home() / "sei_inverse_design"
OLD = "beta_Li3N_negative_direction_escape_GPU_v1_P40_timeout_resume"
NEW = "beta_Li3N_negative_direction_escape_GPU_v1_P40_timeout_resume2"
WORKERS = {"negative_escape": 505, "positive_escape": 504}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    queue = subprocess.check_output(["squeue", "-h", "-o", "%i"], text=True).splitlines()
    if any(row.split("_")[0] in ("504", "505") for row in queue):
        raise ValueError("Source jobs 504/505 are still active")
    source = ROOT / "deployment" / OLD
    target = ROOT / "deployment" / NEW
    if target.exists():
        raise FileExistsError(f"Target package already exists: {target}")
    cfg = json.loads((source / "manifest.json").read_bytes())
    for name, digest in cfg["files"].items():
        if sha(source / name) != digest:
            raise ValueError(f"Source package mutated: {name}")
    target.mkdir()
    for name in cfg["files"]:
        path = target / name
        path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / name, path)

    recovery = []
    for entry in cfg["materials"]:
        case = entry["case"]
        job = WORKERS[case]
        status_dir = ROOT / "campaigns" / OLD / case / f"job_{job}"
        log = ROOT / "logs" / f"beta_escape_P40_resume_504_{entry['index']}.log"
        evidence = log.read_text(errors="replace")
        if f"JOB {job} " not in evidence or "DUE TO TIME LIMIT" not in evidence:
            raise ValueError(f"Missing walltime limit proof for {job}")
        state = json.loads((status_dir / "status.json").read_bytes())
        if state["package_manifest_sha256"] != sha(source / "manifest.json"):
            raise ValueError("Source run used a different manifest")
        rows = json.loads((status_dir / "partial_result.json").read_bytes())
        last = rows[-1]
        if len(rows) != 10 or rows[0]["label"] != "relax_chunk_07" or last["label"] != "relax_chunk_16":
            raise ValueError(f"Unexpected closed chunks for {job}: {len(rows)}")
        if state["current_call"] != "relax_chunk_17":
            raise ValueError(f"Unexpected interrupted call for {job}: {state['current_call']}")
        closed = status_dir / last["label"]
        if sha(closed / "CONTCAR") != last["CONTCAR_sha256"] or sha(closed / "vasprun.xml") != last["XML_sha256"]:
            raise ValueError("Checkpoint integrity failure at relax_chunk_16")
        backend = json.loads((closed / "GPU_backend.json").read_bytes())
        if "GPU_KERNEL_EXECUTED" not in backend["openacc_probe"] or int(backend["Slurm_job_id"]) != job:
            raise ValueError("Missing source GPU kernel evidence at relax_chunk_16")

        restart = target / case / "restart_POSCAR"
        shutil.copyfile(closed / "CONTCAR", restart)
        shutil.copyfile(status_dir / "partial_result.json", target / case / "prior_closed_07_16.json")
        (target / case / "walltime_proof_504.txt").write_text(evidence)
        prior_restart = entry["restart"]
        entry["restart"] = dict(
            source_job=job,
            source_array=504,
            prior_source_job=prior_restart["source_job"],
            prior_manifest_sha256=sha(source / "manifest.json"),
            last_closed=16,
            last_force_eV_A=last["max_force_eV_A"],
            last_energy_eV=last["energy_eV"],
            source_XML_sha256=last["XML_sha256"],
            geometry_sha256=sha(restart),
        )
        recovery.append(dict(case=case, **entry["restart"]))

    driver = (target / "run_endpoint.py").read_text()
    expected_loop = 'for index in range(restart["last_closed"] + 1, config["maximum_chunks"] + 1):'
    if driver.count(expected_loop) != 1:
        raise ValueError("Unexpected driver restart loop in run_endpoint.py")
    compile(driver, "run_endpoint.py", "exec")

    script = (source / "run.sbatch").read_text()
    if script.count(f"deployment/{OLD}") != 1:
        raise ValueError("Unexpected package path in run.sbatch")
    script = script.replace(f"deployment/{OLD}", f"deployment/{NEW}")
    script = script.replace("48:00:00", "96:00:00")
    script = script.replace("beta_escape_P40_resume_%A", "beta_escape_P40_resume2_%A")
    (target / "run.sbatch").write_text(script)

    cfg["case"] = NEW
    cfg["restart_source_case"] = OLD
    cfg["files"] = {
        p.relative_to(target).as_posix(): sha(p)
        for p in sorted(target.rglob("*"))
        if p.is_file() and p.name != "manifest.json"
    }
    (target / "manifest.json").write_text(json.dumps(cfg, indent=2, allow_nan=False) + "\n")
    print(json.dumps(dict(package=str(target), manifest_sha256=sha(target / "manifest.json"), recovery=recovery), indent=2))


if __name__ == "__main__":
    main()
