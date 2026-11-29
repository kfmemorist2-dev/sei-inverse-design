"""Start only the queued carbonate k-mesh controls on otherwise idle single-GPU nodes."""

import hashlib
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REMOTE = "<HPC_ROOT>/sei_inverse_design"
NAME = "carbonate_kfine_idle_GPU_20261121"
CAMPAIGN = "carbonate_tensor_kfine_GPU_20261117"
WORKER = "deployment/sei_continuous_GPU_20261116/worker.py"


def ssh(command):
    return subprocess.check_output(["ssh", "-o", "BatchMode=yes", "battery-server", command], text=True)


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def main():
    gpu_nodes = ssh('sinfo -N -p gpu -h -o "%N|%t|%G"').splitlines()
    idle_single = []
    multi = []
    for row in gpu_nodes:
        node, state, resources = row.split("|")
        match = re.fullmatch(r"gpu:[^:]+:(\d+)(?:\([^)]*\))?", resources)
        if not match or not re.fullmatch(r"gpu\d+", node):
            raise ValueError(f"Unexpected gpu inventory: {row}")
        if int(match[1]) > 1:
            multi.append(node)
        elif state == "idle":
            idle_single.append(node)
    if len(idle_single) != 2 or len(multi) != 2:
        raise RuntimeError(f"Expected two idle single-GPU nodes and two dual-GPU nodes: {gpu_nodes}")
    start = ssh("squeue -h -j 197070 -o '%T|%R'")
    if start.strip() != "PENDING|(Resources)":
        raise RuntimeError(f"Gamma no longer requires this priority arrangement: {start}")
    queue = json.loads((ROOT / "deployment/gamma_priority_drain_20261121/full_tasks.json").read_bytes())
    manifest = ROOT / "deployment" / CAMPAIGN / "manifest.json"
    local = sha(manifest.read_bytes())
    tasks = [row for row in queue["tasks"] if row["package"] == CAMPAIGN]
    assert [row["index"] for row in tasks] == list(range(24))
    assert all(row["manifest_sha256"] == local and not row.get("depends_on") for row in tasks)
    worker = (ROOT / WORKER).read_bytes()
    checks = ssh(f"cd {REMOTE} && sha256sum {WORKER} deployment/{CAMPAIGN}/manifest.json").splitlines()
    if [line.split()[0] for line in checks] != [sha(worker), local]:
        raise ValueError("Remote worker or campaign identity differs")
    snap = f"deployment/{NAME}"
    if ssh(f"cd {REMOTE} && if test -e {snap}; then printf existing; fi"):
        raise FileExistsError(snap)
    folder = ROOT / snap
    folder.mkdir()
    needle = b'QUEUE=ROOT/"deployment/sei_continuous_GPU_20261116"'
    assert worker.count(needle) == 1
    isolated = worker.replace(needle, f'QUEUE=ROOT/"{snap}"'.encode())
    compile(isolated, str(folder / "worker.py"), "exec")
    (folder / "worker.py").write_bytes(isolated)
    payload = json.dumps(dict(tasks=tasks), indent=2).encode()
    (folder / "tasks.json").write_bytes(payload)
    batch = f"""#!/bin/bash
#SBATCH --job-name=sei_carbonate_kfine
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-1%2
#SBATCH --no-requeue
#SBATCH --output={REMOTE}/logs/sei_carbonate_kfine_%A_%a.log
set -euo pipefail
cd {REMOTE}
printf '%s  %s\\n' '{sha(isolated)}' '{snap}/worker.py' '{sha(payload)}' '{snap}/tasks.json' | sha256sum -c -
export SEI_VASP_GPU_APPROVAL={REMOTE}/runtime/VASP_GPU_approved.json
exec {REMOTE}/runtime/chunked_recovery_env_v3/bin/python {REMOTE}/{snap}/worker.py
"""
    (folder / "run.sbatch").write_text(batch, encoding="utf-8", newline="\n")
    subprocess.run(["scp", "-q", "-r", str(folder), f"battery-server:{REMOTE}/deployment/"], check=True)
    # Reserve both dual-card hosts for gamma. The ordinary queue stays unconstrained.
    exclude = ",".join(sorted(multi))
    response = ssh(f"cd {REMOTE} && bash -n {snap}/run.sbatch && sbatch --parsable --exclude={exclude} {snap}/run.sbatch")
    job = response.strip().split(";")[0]
    assert job.isdecimal()
    receipt = dict(
        job=job, priority_gamma_job=197070, campaign=CAMPAIGN,
        task_ids=[row["id"] for row in tasks], idle_single_gpu_nodes=idle_single,
        temporary_dual_node_exclusion=multi, worker_sha256=sha(isolated), manifest_sha256=local,
        task_sha256=sha(payload), initial_squeue=ssh(f"squeue -j {job},197070 -h -o '%i|%T|%R'").splitlines(),
    )
    (ROOT / "results/carbonate_cut_precision_raw_20261120/idle_kfine_GPU_submission.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(job, *receipt["initial_squeue"], sep="\n")


if __name__ == "__main__":
    main()
