"""Close stale SEI claims when the login-node Slurm ledger confirms NODE_FAIL."""

import argparse
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from tempfile import NamedTemporaryFile


CLAIMS = {
    "sei_missing_parent_and_Cu_relax_20261117_0": "196945",
    "sei_missing_parent_and_Cu_relax_20261117_1": "196896",
    "sei_missing_parent_and_Cu_relax_20261117_2": "196895",
    "sei_cause_repair_wave4_20261116_2": "196901",
    "sei_cause_repair_wave4_20261116_3": "196902",
}


def plan(root):
    jobs = ",".join(CLAIMS.values())
    ledger = subprocess.check_output(
        ["sacct", "-X", "-n", "-P", "-j", jobs, "-o", "JobID,JobIDRaw,State,ExitCode,End,NodeList"],
        text=True,
    )
    rows = [line.split("|") for line in ledger.splitlines()]
    in_queue = subprocess.check_output(["squeue", "-h", "-o", "%i"], text=True).splitlines()
    at = datetime.now(timezone.utc).isoformat()
    changes = []
    for claim, worker in CLAIMS.items():
        proof, = (row for row in rows if len(row) == 6 and row[1] == worker)
        job, _, state, exit_status, ended, node = proof
        if state != "NODE_FAIL" or ended in {"", "Unknown", "None"} or job in in_queue or worker in in_queue:
            raise ValueError(f"Worker {worker} lacks exclusive terminal node-failure evidence")
        path = root / "campaigns/sei_continuous_GPU_20261116" / claim / "status.json"
        original = path.read_bytes()
        before = json.loads(original)
        if (str(before["worker_job"]) != worker or before["node"] != node or before["task"]["id"] != claim
                or before["stage"] != "claimed" or before.get("finished_utc")):
            raise ValueError(f"Claim changed: {claim}")
        after = dict(before, stage="interrupted_worker_requires_cause_review", finished_utc=at,
                     scheduler_terminal_proof=[state, exit_status], scheduler_end_reported=ended,
                     recovery_kind="login_node_accounting_reconciliation", scientific_admission=False)
        changes.append(dict(path=path.relative_to(root).as_posix(), original_sha256=hashlib.sha256(original).hexdigest(),
                            accounting=proof, before=before, after=after))
    return changes


def apply(root, changes):
    for change in changes:
        path = root / change["path"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != change["original_sha256"]:
            raise ValueError(f"Claim changed during preparation: {path}")
        with NamedTemporaryFile(dir=path.parent, mode="w", encoding="utf-8", delete=False) as handle:
            json.dump(change["after"], handle, indent=2, allow_nan=False)
            handle.write("\n")
            pending = Path(handle.name)
        pending.chmod(path.stat().st_mode & 0o777)
        pending.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    changes = plan(args.root)
    if args.apply:
        receipt = args.root / "campaigns/sei_continuous_GPU_20261116/node_failed_claim_reconciliation_20261123.json"
        with receipt.open("x", encoding="utf-8") as handle:
            json.dump(changes, handle, indent=2, allow_nan=False)
            handle.write("\n")
        apply(args.root, changes)
    for change in changes:
        print(change["path"], change["accounting"])


if __name__ == "__main__":
    main()
