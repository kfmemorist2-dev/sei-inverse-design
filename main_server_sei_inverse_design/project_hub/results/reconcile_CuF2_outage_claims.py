"""Close stale CuF2 watchdog claims against Slurm and the frozen recovery array."""

import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path.home() / "sei_inverse_design"
RECOVERY = ROOT / "deployment/CuF2_power_recovery_20261124"
CLAIMS = ROOT / "campaigns/sei_continuous_GPU_20261116"
ARRAY = 200254
EXPECTED_MANIFEST = "fec02b5eb9e1f5f1a097a2d4c3a31504d62b24374f32fd4f5cb5ec60dbe542b8"


def main():
    manifest = (RECOVERY / "manifest.json").read_bytes()
    if hashlib.sha256(manifest).hexdigest() != EXPECTED_MANIFEST:
        raise ValueError("Recovery manifest differs from the submitted package")
    config = json.loads(manifest)
    recovery = {e["recovery"]["source_job"]: (i, e) for i, e in enumerate(config["materials"])}
    if len(recovery) != 6:
        raise ValueError("Expected six recovery jobs")
    allocation = subprocess.check_output(["scontrol", "show", "job", "-o", str(ARRAY)], text=True)
    if f"ArrayJobId={ARRAY}" not in allocation or f"Command={RECOVERY}/run.sbatch" not in allocation:
        raise ValueError("Recovery array identity differs")
    ledger = subprocess.check_output(
        ["sacct", "-X", "-n", "-P", "-j", ",".join(map(str, recovery)),
         "-o", "JobIDRaw,State,ExitCode,End,NodeList"], text=True)
    proof = {int(r[0]): r[1:] for line in ledger.splitlines() if len(r := line.split("|")) == 5}
    if set(proof) != set(recovery) or any(r[0] != "NODE_FAIL" for r in proof.values()):
        raise ValueError("Scheduler did not confirm all six interrupted jobs")
    bound = {}
    for path in CLAIMS.glob("sei_missing_parent_and_Cu_relax_20261117_*/status.json"):
        payload = path.read_bytes()
        claim = json.loads(payload)
        if (job := int(claim["worker_job"])) not in recovery:
            continue
        index, entry = recovery[job]
        predecessor = entry["recovery"]
        if job in bound or claim["task"]["material"] != entry["case"]:
            raise ValueError("Old claim does not match its recovery branch")
        state, code, end, node = proof[job]
        if [state, code, end, node] != predecessor["terminal"]:
            raise ValueError("Scheduler proof changed from frozen recovery input")
        bound[job] = (path, payload, claim, dict(array=ARRAY, index=index, next_chunk=predecessor["next_chunk"],
                     manifest_sha256=EXPECTED_MANIFEST))
    if set(bound) != set(recovery):
        raise ValueError("Could not prove all six worker claims")
    now = datetime.now(timezone.utc)
    directory = ROOT / "bundles/CuF2_claim_reconciliation" / now.strftime("%Y%m%dT%H%M%SZ")
    directory.mkdir(parents=True)
    changes = []
    for job, (path, original, claim, binding) in bound.items():
        if path.read_bytes() != original:
            raise ValueError(f"Claim changed during verification: {job}")
        if claim["stage"] not in {"claimed", "interrupted_worker_requires_cause_review"}:
            raise ValueError(f"Unexpected predecessor state: {job}")
        (directory / f"job{job}_original.json").write_bytes(original)
        claim.update(stage="interrupted_worker_requires_cause_review", scheduler_terminal_proof=proof[job][:2],
                     scheduler_terminal_local_time=proof[job][2], recovery_submission=binding,
                     finished_utc=claim.get("finished_utc") or now.isoformat())
        updated = (json.dumps(claim, indent=2) + "\n").encode()
        (directory / f"job{job}_reconciled.json").write_bytes(updated)
        pending = path.with_name(f"status.reconcile.{job}.tmp")
        pending.write_bytes(updated)
        pending.replace(path)
        changes.append(dict(source_job=job, task=claim["task"]["id"], recovery=binding, state=proof[job][0],
                            status_sha256=hashlib.sha256(updated).hexdigest()))
    (directory / "sacct.txt").write_text(ledger)
    (directory / "scontrol.txt").write_text(allocation)
    (directory / "CuF2_claim_reconciliation_20261125.json").write_text(
        json.dumps(dict(reconciled_utc=now.isoformat(), changes=changes), indent=2) + "\n")
    print(directory.relative_to(ROOT))


if __name__ == "__main__":
    main()
