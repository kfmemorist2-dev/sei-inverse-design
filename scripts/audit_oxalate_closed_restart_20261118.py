"""Replay the final oxalate calculation using its verified restart lineage."""
import json
import zipfile
from pathlib import Path

from audit_oxalate_isolated_Level1_v2 import ROOT, audit_terminal, sha, source_preflight

CASE = "oxalate_Level1_closed_restart_GPU_v3"
FOLDER = ROOT / "results/node_fail_recovery_20261118/oxalate196731"


def audit(receipt_path):
    _, _, original, _ = source_preflight()
    submitted = json.loads((ROOT / "results/oxalate_closed_restart_GPU_v3_submission.json").read_bytes())
    package = ROOT / "deployment" / CASE
    manifest = (package / "manifest.json").read_bytes()
    cfg = json.loads(manifest)
    assert sha(manifest) == submitted["package_manifest_sha256"]
    prior = (package / "previous_failed_closed_chunks_audit.json").read_bytes()
    seed = (package / "restart_seed_POSCAR").read_bytes()
    assert sha(prior) == cfg["previous_failed_closed_chunks_audit_sha256"]
    retained = json.loads(prior)
    assert retained["original_closed_source"]["source_job"] == cfg["previous_failed_job"]
    assert retained["original_closed_source"]["restart_sha256"] == sha(seed) == cfg["restart_seed_CONTCAR_sha256"]
    assert retained["raw_checks"][-1]["CONTCAR_sha256"] == sha(seed)
    receipt = json.loads(receipt_path.read_bytes())
    with zipfile.ZipFile(ROOT / receipt["local_file"]) as archive:
        assert archive.read("executed_archiver.py") == (ROOT / "scripts/archive_oxalate_closed_restart_v3.py").read_bytes()
    result = audit_terminal(package, cfg, original, {"Slurm_job": submitted["job"]},
                            receipt_path, campaign=CASE, eligible_nodes=submitted["eligible_nodes"])
    result["analyzer_sha256"] = sha(Path(__file__).read_bytes())
    return result


if __name__ == "__main__":
    receipt = json.loads((FOLDER / "archive_196732.json").read_bytes())
    archive = FOLDER / Path(receipt["archive"]).name
    assert sha(archive.read_bytes()) == receipt["sha256"] and archive.stat().st_size == receipt["bytes"]
    receipt.update(local_file=archive.relative_to(ROOT).as_posix(), transfer_SHA_and_length_verified=True)
    target = FOLDER / "collection_receipt.json"
    target.write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    result = audit(target)
    (FOLDER / "analysis.json").write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    (FOLDER / "analysis.executed_analyzer.py").write_bytes(Path(__file__).read_bytes())
    print(json.dumps({"parent": result["material_id"], "stages": len(result["raw_checks"]),
                      "final_reference": result["final_reference"]}))

