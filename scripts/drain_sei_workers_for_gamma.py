"""Let active SEI calculations finish before releasing GPUs for gamma phosphate."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path


GAMMA = "197070"
ROOT = Path("<HPC_ROOT>/sei_inverse_design")
QUEUE = ROOT / "deployment/sei_continuous_GPU_20261116"
HANDOFF = ROOT / "deployment/gamma_GPU_handoff_20261123"

RESTORE = """#!/bin/bash
set -euo pipefail
cd <HPC_ROOT>/sei_inverse_design
handoff=deployment/gamma_GPU_handoff_20261123
queue=deployment/sei_continuous_GPU_20261116
(
    flock -x 9
    if cmp -s "$queue/tasks.json" "$handoff/drained_tasks.json"; then
        next="$queue/tasks.gamma.${SLURM_JOB_ID}.tmp"
        cp "$handoff/full_tasks.json" "$next"
        mv "$next" "$queue/tasks.json"
    elif ! cmp -s "$queue/tasks.json" "$handoff/full_tasks.json"; then
        echo "Queue changed externally; preserving the current manifest" >&2
    fi
) 9>"$handoff/restore.lock"
exec bash "$queue/run_backfill_20261119.sbatch"
"""


def slurm(*args):
    return subprocess.check_output(args, text=True).strip()


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    queue_file = QUEUE / "tasks.json"
    full = queue_file.read_bytes()
    original = json.loads(full)
    tasks = original["tasks"]
    if not tasks or len({task["id"] for task in tasks}) != len(tasks):
        raise ValueError("Expected a unique, nonempty shared queue")
    gamma = slurm("scontrol", "show", "job", "-o", GAMMA)
    if not all(token in gamma.split() for token in ("JobState=PENDING", "Reason=Resources",
                                                     "Dependency=(null)", "TresPerNode=gres:gpu:2")):
        raise ValueError("Gamma Slurm state changed; re-evaluate before draining")
    live = slurm("squeue", "-p", "gpu", "-u", "hpc_user", "-t", "R", "-h", "-o", "%i %j %N %b")
    if sum(line.endswith("gres:gpu:1") and " sei_" in line for line in live.splitlines()) != 6:
        raise ValueError("Expected six running single-GPU SEI workers")
    if sys.argv[1:] != ["--apply"]:
        print(json.dumps(dict(gamma=GAMMA, manifest_sha256=sha(full), tasks=len(tasks), active=live.splitlines())))
        return
    HANDOFF.mkdir()
    drained = (json.dumps(dict(original, tasks=[]), indent=2) + "\n").encode()
    for name, payload in (("full_tasks.json", full), ("drained_tasks.json", drained),
                          ("restore.sbatch", RESTORE.encode())):
        (HANDOFF / name).write_bytes(payload)
    subprocess.run(["bash", "-n", str(HANDOFF / "restore.sbatch")], check=True)
    restore_job = slurm(
        "sbatch", "--parsable", "-p", "gpu", "--gres=gpu:1", "--nodes=1", "--ntasks=1", "--cpus-per-task=2",
        "--array=0-3%4", "--no-requeue", "--dependency=after:" + GAMMA, "--job-name=sei_restore_after_gamma_start",
        "--output=" + str(ROOT / "logs/sei_restore_gamma_%A_%a.log"), str(HANDOFF / "restore.sbatch"),
    ).split(";")[0]
    state = slurm("scontrol", "show", "job", "-o", restore_job)
    if "Dependency=after:" + GAMMA not in state or "JobState=PENDING" not in state:
        raise ValueError(f"Restore job did not enter the expected dependency: {restore_job}")
    receipt = dict(gamma_job=int(GAMMA), restore_job=int(restore_job), tasks_preserved=len(tasks),
                   full_sha256=sha(full), drained_sha256=sha(drained), active_workers=live.splitlines(),
                   restore_scheduler=state)
    (HANDOFF / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    latest = slurm("scontrol", "show", "job", "-o", GAMMA)
    if queue_file.read_bytes() != full or "JobState=PENDING" not in latest.split():
        raise ValueError("Shared queue or gamma dispatch changed during preparation; manifest preserved")
    temp = queue_file.with_name("tasks.gamma_drain_20261123.tmp")
    with temp.open("xb") as handle:
        handle.write(drained)
    temp.replace(queue_file)
    print(json.dumps(receipt))


if __name__ == "__main__":
    main()
