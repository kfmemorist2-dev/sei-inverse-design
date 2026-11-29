"""Drain the continuous workers at a science boundary and restore via Slurm."""

import hashlib
import json
import re
import shlex
import subprocess
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REMOTE = "<HPC_ROOT>/sei_inverse_design"
QUEUE = "deployment/sei_continuous_GPU_20261116/tasks.json"
DRIVER = f"{REMOTE}/deployment/sei_continuous_GPU_20261116/run_backfill_20261119.sbatch"
PACKAGE = "gamma_priority_drain_20261121"
GAMMA = 197070
OXIDE = 200002


def ssh(command):
    return subprocess.check_output(["ssh", "-o", "BatchMode=yes", "battery-server", command])


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def write(path, payload):
    path.write_text(payload, encoding="utf-8", newline="\n")


def stage():
    location = ROOT / "deployment" / PACKAGE
    location.mkdir()
    before = ssh(f"cd {REMOTE} && cat {QUEUE}")
    full = json.loads(before)
    tasks = full["tasks"]
    if len({task["id"] for task in tasks}) != len(tasks):
        raise ValueError("Continuous task IDs must be unique")
    if full.get("mode") != "resume_lithium_first_20261120" or len(tasks) < 50:
        raise ValueError("Expected the regular continuous queue")
    retained = [task for task in tasks if task["package"] == "carbonate_tensor_cut1150_GPU_20261117"]
    if {task["index"] for task in retained} != set(range(24)) or any(t.get("depends_on") for t in retained):
        raise ValueError("Expected a self-contained set of 24 high-cutoff strain points")
    draining = (json.dumps({**full, "tasks": retained, "mode": PACKAGE}, indent=2) + "\n").encode()
    (location / "full_tasks.json").write_bytes(before)
    (location / "draining_tasks.json").write_bytes(draining)
    here = f"deployment/{PACKAGE}"
    write(location / "restore.sbatch", f"""#!/bin/bash
#SBATCH --job-name=sei_restore_gamma
#SBATCH --partition=node1,node2,node3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:05:00
#SBATCH --output={REMOTE}/logs/sei_restore_gamma_%j.log
set -euo pipefail
cd {REMOTE}
printf '%s  %s\\n' '{sha(before)}' '{here}/full_tasks.json' '{sha(draining)}' '{QUEUE}' | sha256sum -c -
tmp="{QUEUE}.restore.${{SLURM_JOB_ID}}"
cp {here}/full_tasks.json "$tmp"
mv "$tmp" {QUEUE}
sha256sum {QUEUE}
""")
    # Publish the restoration mechanism before shortening the live task list.
    subprocess.run(["scp", "-q", "-r", str(location), f"battery-server:{REMOTE}/deployment/"], check=True)
    return here, before, draining


def parse_job(response):
    identifier = response.decode().strip().split(";", 1)[0]
    if not re.fullmatch(r"\d+", identifier):
        raise ValueError(f"Unexpected sbatch response: {response!r}")
    return int(identifier)


def main():
    for job in (GAMMA, OXIDE):
        state = ssh(f"scontrol show job {job} -o").decode()
        if "JobState=PENDING" not in state or "Dependency=(null)" not in state:
            raise RuntimeError(f"Unexpected initial Slurm state for {job}: {state}")
    here, before, draining = stage()
    restore = parse_job(ssh(f"cd {REMOTE} && sbatch --parsable --hold --dependency=after:{GAMMA}:{OXIDE} {here}/restore.sbatch"))
    restart = parse_job(ssh(f"sbatch --parsable --dependency=afterok:{restore} --array=0-3%4 {DRIVER}"))
    receipt = dict(gamma_job=GAMMA, Li2O_job=OXIDE, restore_job=restore, workers=restart,
                   full_queue_sha256=sha(before), draining_queue_sha256=sha(draining))
    report = ROOT / "results" / f"{PACKAGE}.json"
    write(report, json.dumps(receipt, indent=2) + "\n")
    # A single-GPU allocation must not consume the first GPU to free on the
    # candidate two-GPU node before gamma acquires both GPU slots.
    ssh(f"scontrol update JobId={OXIDE} Dependency=after:{GAMMA}")
    command = f"""
set -eu
cd {shlex.quote(REMOTE)}
printf '%s  %s\\n' '{sha(before)}' '{QUEUE}' '{sha(draining)}' '{here}/draining_tasks.json' | sha256sum -c -
cp {here}/draining_tasks.json {QUEUE}.{PACKAGE}.tmp
mv {QUEUE}.{PACKAGE}.tmp {QUEUE}
scontrol release {restore}
sha256sum {QUEUE}
squeue -j {GAMMA},{OXIDE},{restore},{restart} -h -o '%i %j %T %R'
"""
    receipt.update(activated_utc=datetime.now(timezone.utc).isoformat(),
                   activation_output=ssh(command).decode().splitlines())
    write(report, json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
