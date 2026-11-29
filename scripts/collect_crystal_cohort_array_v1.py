"""Collect terminal public Level1 array evidence and replay the independent audit."""
from pathlib import Path, PurePosixPath
import argparse
import hashlib
import json
import subprocess
import zipfile

from audit_closed_level1_GPU_case_v1 import ROOT, audit_case, RECOVERY_BATCHES, effective_submission

REMOTE = "battery-server:<HPC_ROOT>/sei_inverse_design/bundles/"
PRIVATE = {"POTCAR", "WAVECAR", "CHG", "CHGCAR", "WAVEDER"}


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--wave", type=int, choices=(3, 4, 5))
    mode.add_argument("--recovery-batch", choices=tuple(RECOVERY_BATCHES))
    parser.add_argument("--index", type=int, required=True)
    args = parser.parse_args()
    wave, index = args.wave, args.index
    batch = args.recovery_batch
    campaign = RECOVERY_BATCHES[batch] if batch else f"crystal_level1_GPU_wave{wave}_v1"
    submission_file = f"{campaign}_submission.json" if batch else f"crystal_cohort_GPU_wave{wave}_submission_v1.json"
    submission = json.loads((ROOT / "results" / submission_file).read_bytes())
    submission = effective_submission(submission, index)
    case = submission["case"]
    manifest = json.loads((ROOT / "deployment" / case / "manifest.json").read_bytes())
    if not 0 <= index < len(manifest["materials"]):
        raise ValueError("Array index out of range")
    entry = manifest["materials"][index]
    alias = f"{submission['job']}_{index}"
    queue = subprocess.run([
        "ssh", "-o", "BatchMode=yes", "battery-server",
        f"squeue --array -h -j {alias} -o '%i|%T|%N'",
    ], text=True, capture_output=True)
    if queue.returncode and "Invalid job id specified" not in queue.stderr:
        raise RuntimeError("Live scheduler query failed: " + queue.stderr)
    members = [row.strip().split("|") for row in queue.stdout.splitlines() if row.split("|")[0] == alias]
    if members:
        if len(members) != 1:
            raise ValueError("Ambiguous live array member")
        print(json.dumps(dict(array_member=alias, state=members[0][1], node=members[0][2],
                              collection_pending=True, parent_admitted=False)))
        return
    status = subprocess.check_output([
        "ssh", "-o", "BatchMode=yes", "battery-server",
        f"sacct -X -j {alias} -n -P -o JobID,JobIDRaw,State,ExitCode,NodeList",
    ], text=True)
    rows = [row.strip() for row in status.splitlines() if row.split("|")[0] == alias]
    if len(rows) != 1:
        raise ValueError("No unique scheduler row for the array member")
    _, raw, state, code, node = rows[0].split("|")
    if not raw.isdecimal() or (state, code) != ("COMPLETED", "0:0") or node not in submission["eligible_nodes"]:
        raise ValueError("Array member has no successful GPU closure")
    dest = ROOT / "results" / (f"{campaign}_raw" if batch else f"crystal_cohort_GPU_wave{wave}_raw") / f"job{raw}"
    dest.mkdir(parents=True, exist_ok=True)
    remote_receipt = dest / f"job{raw}.json"
    archive = dest / f"job{raw}.zip"
    for path in (remote_receipt, archive):
        if not path.exists():
            staged = path.with_suffix(path.suffix + ".partial")
            subprocess.run(["scp", f"{REMOTE}{case}/{path.name}", str(staged)], check=True)
            staged.replace(path)
    receipt = json.loads(remote_receipt.read_bytes())
    if (receipt["source_job"], receipt["array_job"], receipt["index"], receipt["material_id"]) != (
        int(raw), submission["job"], index, entry["material_id"]
    ) or receipt["scientific_admission"]:
        raise ValueError("Unexpected archive source")
    if archive.stat().st_size != receipt["bytes"] or hashlib.sha256(archive.read_bytes()).hexdigest() != receipt["sha256"]:
        raise ValueError("Archive transfer does not match remote receipt")
    with zipfile.ZipFile(archive) as evidence:
        names = evidence.namelist()
        if len(names) != len(set(names)) or any(
            PurePosixPath(n).is_absolute() or ".." in PurePosixPath(n).parts or
            "\\" in n or ":" in n or PurePosixPath(n).name in PRIVATE for n in names
        ):
            raise ValueError("Unexpected public archive members")
        prefix = f"campaigns/{campaign}/{entry['case']}/job_{raw}/"
        runtime = json.loads(evidence.read(prefix + "status.json"))
    receipt.update(case=entry["case"], local_file=archive.relative_to(ROOT).as_posix(),
                   scheduler_node=node, scheduler_row=rows[0],
                   transfer_SHA_and_length_verified=True, licensed_payload_included=False)
    receipt.update({"recovery_batch": batch} if batch else {"cohort_wave": wave})
    path = dest / "collection_receipt.json"
    path.write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    (dest / "scheduler_accounting.txt").write_text(status, encoding="utf-8")
    if runtime["stage"] != "closed_parent_requires_independent_raw_audit":
        print(json.dumps(dict(job=raw, stage=runtime["stage"], raw_archive_verified=True, parent_admitted=False)))
        return
    report = json.loads(json.dumps(audit_case(ROOT, path), allow_nan=False))
    analysis = dest / "analysis.json"
    executed = dest / "analysis.executed_analyzer.py"
    if analysis.exists():
        retained = json.loads(analysis.read_bytes())
        if hashlib.sha256(executed.read_bytes()).hexdigest() != retained["analyzer_sha256"]:
            raise ValueError("Retained executed auditor differs")
        dynamic = {"checked_utc", "analyzer_sha256"}
        if {k:v for k,v in retained.items() if k not in dynamic} != {k:v for k,v in report.items() if k not in dynamic}:
            raise ValueError("Repeated raw audit differs from retained scientific record")
    else:
        executed.write_bytes((ROOT / "scripts/audit_closed_level1_GPU_case_v1.py").read_bytes())
        with analysis.open("x", encoding="utf-8") as output:
            json.dump(report, output, indent=2, allow_nan=False)
    print(json.dumps(dict(job=raw, case=entry["case"], stages=len(report["raw_checks"]),
                          parent_and_controls_verified=True)))


if __name__ == "__main__":
    main()
