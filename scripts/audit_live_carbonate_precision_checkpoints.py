"""Reconstruct only closed carbonate relaxations inside active high-cutoff jobs."""

import argparse
import json
import re
import subprocess
import tempfile
import zipfile
from pathlib import Path

from audit_carbonate_chunked_pilot_v3 import ROOT, audit_leaf, sha

REMOTE = "<HPC_ROOT>/sei_inverse_design"
CASE = "carbonate_tensor_cut1150_GPU_20261117"
PACKAGE = ROOT / "deployment" / CASE
OUTPUT = ROOT / "results/carbonate_precision_closed_checkpoints_20261121"
WATCH = ((7, 197053), (8, 197054))
PUBLIC = (
    "POSCAR", "CONTCAR", "INCAR", "KPOINTS", "vasprun.xml", "OUTCAR", "vasp.stdout",
    "GPU_backend.json", "resident_memory_samples.json", "input_text_encoding.json",
)


def remote(command):
    return subprocess.check_output(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8",
                                    "battery-server", command])


def fetch(index, job, destination):
    prefix = f"campaigns/{CASE}/point_{index:02d}/job_{job}"
    meta = remote(f"cat -- {REMOTE}/{prefix}/partial_result.json")
    saved = json.loads(meta)["points"]
    labels = []
    for row in saved:
        label = row["label"]
        if not re.fullmatch(r"relax_chunk_\d{2}", label):
            break
        labels.append(label)
    if labels != [f"relax_chunk_{i:02d}" for i in range(1, len(labels)+1)]:
        raise ValueError("Live manifest does not identify a contiguous closed prefix")
    if not labels:
        raise ValueError("No closed relaxation call to collect")
    state = remote(f"cat -- {REMOTE}/{prefix}/status.json")
    package_sha = sha((PACKAGE / "manifest.json").read_bytes())
    documented = json.loads(state)
    assert documented["Slurm_job"] == str(job) and documented["package_manifest_sha256"] == package_sha
    scheduler = remote(f"sacct -X -j {job} -n -P -o JobIDRaw,State,NodeList").decode().splitlines()
    assert any(row.split("|")[0] == str(job) and row.split("|")[2] == documented["hostname"] for row in scheduler)
    output = destination / f"point_{index:02d}_job_{job}.zip"
    with tempfile.TemporaryDirectory(prefix="sei_carbonate_") as tmp:
        stage = Path(tmp)
        batch = [f'lcd "{stage.as_posix()}"']
        for folder in labels:
            (stage / folder).mkdir()
            for item in PUBLIC:
                batch.append(f"get {REMOTE}/{prefix}/{folder}/{item} {folder}/{item}")
        subprocess.run(["sftp", "-q", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8", "-b", "-",
                        "battery-server"], input="\n".join(batch) + "\n", text=True, check=True,
                       stdout=subprocess.DEVNULL)
        current = json.loads(remote(f"cat -- {REMOTE}/{prefix}/partial_result.json"))["points"]
        if current[:len(labels)] != saved[:len(labels)]:
            raise ValueError("An already observed closed point changed during collection")
        with zipfile.ZipFile(output, "x", zipfile.ZIP_DEFLATED) as archive:
            archive.writestr("source_partial_result.json", meta)
            archive.writestr("source_status.json", state)
            archive.writestr("scheduler_snapshot.txt", "\n".join(scheduler) + "\n")
            for folder in labels:
                for item in PUBLIC:
                    archive.write(stage / folder / item, f"{folder}/{item}")
    return output


def recheck(index, job, archive):
    config = json.loads((PACKAGE / "manifest.json").read_bytes())
    seed_name = config["points"][index]["POSCAR_file"]
    position = (PACKAGE / seed_name).read_bytes()
    assert sha(position) == config["files"][seed_name]
    stages = []
    with zipfile.ZipFile(archive) as raw:
        rows = json.loads(raw.read("source_partial_result.json"))["points"]
        for row in rows:
            label = row["label"]
            if not label.startswith("relax_chunk_"):
                break
            actual, proof, position = audit_leaf(raw, label + "/", position, True, PACKAGE, config, str(job), index)
            assert all(row[key] == value for key, value in actual.items())
            stages.append(dict(label=label, **actual, **proof))
    force_limit = config["force_limit_eV_A"]
    suffix = 0
    for row in reversed(stages):
        if row["max_force_eV_A"] > force_limit:
            break
        suffix += 1
    return dict(
        point=index, worker_job=job, archive_file=archive.name, archive_sha256=sha(archive.read_bytes()),
        closed_relaxation_chunks=stages, consecutive_force_gates_at_capture=suffix, force_limit_eV_A=force_limit,
        terminal_static_admitted=False, complete_tensor_admitted=False,
        last_evaluated_force_represents_restart_CONTCAR_only_if_geometry_matches=True,
    )


def main():
    if not __debug__:
        raise RuntimeError("Live raw replay requires Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--point", nargs=2, type=int, action="append", metavar=("INDEX", "JOB"))
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    destination = args.output.resolve()
    if args.point and destination == OUTPUT:
        raise ValueError("Use a distinct output folder for new checkpoints")
    destination.mkdir(parents=True, exist_ok=True)
    watch = args.point or WATCH
    if any(not 0 <= point < 24 or job <= 0 for point, job in watch):
        raise ValueError("Invalid strain index or scheduler handle")
    reports = []
    for point, job in watch:
        filename = destination / f"point_{point:02d}_job_{job}.zip"
        archive = filename if filename.exists() else fetch(point, job, destination)
        reports.append(recheck(point, job, archive))
    report = dict(scope="Closed relaxation calls from live worker checkpoints only. "
                 "A bounded call may leave CONTCAR at an unevaluated next geometry. "
                 "An independent terminal static remains necessary for cutoff-tensor admission.",
                 controls=reports, new_terminal_DFT_elastic_point_admitted=False)
    (destination / "analysis.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for proof in reports:
        print(proof["point"], [(r["label"], r["max_force_eV_A"]) for r in proof["closed_relaxation_chunks"]])


if __name__ == "__main__":
    main()
