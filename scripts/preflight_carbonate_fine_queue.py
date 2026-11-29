"""Verify that the saved Slurm resume payload includes all fine k-grid points."""

import hashlib
import json
import shlex
import subprocess
from datetime import datetime, timezone
from pathlib import Path

from gamma_mesh_contract import unshifted_gamma_mesh
from pymatgen.io.vasp import Incar

ROOT = Path(__file__).resolve().parents[1]
REMOTE = "<HPC_ROOT>/sei_inverse_design"
RESUME = Path("deployment/gamma_priority_drain_20261121/full_tasks.json")
PACKAGE = Path("deployment/carbonate_tensor_kfine_GPU_20261117")
OUT = ROOT / "results/carbonate_cut_precision_raw_20261120/fine_mesh_queue_preflight.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ssh(command):
    return subprocess.check_output(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8",
                                    "battery-server", command], text=True)


def main():
    full = json.loads((ROOT / RESUME).read_bytes())
    selected = [(i + 1, row) for i, row in enumerate(full["tasks"]) if row["package"] == PACKAGE.name]
    manifest = PACKAGE / "manifest.json"
    manifest_hash = sha(ROOT / manifest)
    spec = json.loads((ROOT / manifest).read_bytes())
    mesh = unshifted_gamma_mesh((ROOT / PACKAGE / "KPOINTS").read_text(encoding="ascii"))
    encut = Incar.from_file(ROOT / PACKAGE / "template_INCAR")["ENCUT"]
    if mesh != spec["kmesh"] or encut != spec["ENCUT_eV"] or (mesh, encut) != ([12, 12, 9], 1050):
        raise ValueError("Unexpected fine mesh and cutoff controls")
    if [task["index"] for _, task in selected] != list(range(24)):
        raise ValueError("The preserved resume queue must contain all 24 strain points")
    required = {RESUME: sha(ROOT / RESUME), manifest: manifest_hash}
    for _, task in selected:
        index = task["index"]
        point = spec["points"][index]
        if task["manifest_sha256"] != manifest_hash or task.get("depends_on"):
            raise ValueError(f"Incorrect queue identity at fine-mesh index {index}")
        seed = point["POSCAR_file"]
        if spec["files"][seed] != point["source_CONTCAR_sha256"]:
            raise ValueError(f"Fine-grid geometry differs from its vetted predecessor: {index}")
    for filename, expected in spec["files"].items():
        path = PACKAGE / filename
        if sha(ROOT / path) != expected:
            raise ValueError(f"Local file checksum differs: {path}")
        required[path] = expected
    manifest_lines = "".join(f"{digest}  {path.as_posix()}\n" for path, digest in required.items())
    checksums = ssh(f"cd {REMOTE} && printf '%s' {shlex.quote(manifest_lines)} | sha256sum -c -")
    jobs = ssh("for j in 197070 200002 199921 200050 200051; do "
               'scontrol show job "$j" -o | tr " " "\\n" | '
               'grep -E "^(JobId|Priority|JobState|Reason|Dependency|ReqNodeList)=" | xargs; done')
    result = dict(
        checked_utc=datetime.now(timezone.utc).isoformat(), preserved_queue_count=len(full["tasks"]),
        kmesh=mesh, cutoff_eV=encut, queue_positions=[position for position, _ in selected],
        remote_sha256_verified=checksums.splitlines(), current_scheduler_evidence=jobs.splitlines(),
        fine_tensor_admitted=False,
    )
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"{len(required)} remote checksums and {len(selected)} fine-grid queue entries verified")
    print(jobs, end="")


if __name__ == "__main__":
    main()
