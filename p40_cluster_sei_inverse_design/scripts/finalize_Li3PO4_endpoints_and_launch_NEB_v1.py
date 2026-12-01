#!/usr/bin/env python3
"""Finalize Li3PO4 strict-parent endpoints after GPU relaxation, then launch the
audited charged-NEB driver (queue_charged_NEB_driver_v1.py).

Stage contract:
  1. queue/<endpoint-job>/result.json must contain exactly two endpoint rows
     (initial, final) with force_converged=True and matching electron contract.
  2. campaign dir campaigns/dedicated_charged_endpoints_v1/<endpoint-job>/<label>
     holds relaxed CONTCAR/vasprun.xml etc. produced by
     queue_Li2O_strict_parent_generators_v1.py.
  3. Copies them into deployment/<package>/{initial,final}, refreshes
     manifest.json "files" and audit.json endpoint records (accepted=True),
     then runs the NEB driver in the same job.
"""
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--project", type=Path, required=True)
    p.add_argument("--endpoint-job", required=True)
    p.add_argument("--package", required=True)
    p.add_argument("--neb-job", required=True)
    p.add_argument("--gpu", type=int, required=True)
    p.add_argument("--ediff", type=float, default=1e-8)
    p.add_argument("--climb-fmax", type=float, default=0.04)
    args = p.parse_args()
    root = args.project.resolve()
    package = root / "deployment" / args.package
    out = root / "queue" / args.endpoint_job

    manifest = json.loads((package / "manifest.json").read_text())
    audit = json.loads((package / "audit.json").read_text())
    meta = manifest["metadata"]
    report = json.loads((out / "result.json").read_text())
    rows = report["results"]
    if len(rows) != 2 or {r["endpoint"] for r in rows} != {"initial", "final"}:
        raise SystemExit("endpoint relaxation result.json must contain initial+final")
    campaign = root / "campaigns/dedicated_charged_endpoints_v1" / args.endpoint_job
    copies = ["INCAR", "KPOINTS", "POSCAR", "CONTCAR", "vasprun.xml"]

    for row in rows:
        label = row["endpoint"]
        if row.get("force_converged") is not True:
            raise SystemExit(f"{label} endpoint not force-converged: {row.get('max_force_eV_A')}")
        if row["charge_e"] != meta["charge_e"] or row["NELECT"] != meta["NELECT"]:
            raise SystemExit(f"{label} electron contract differs")
        src = campaign / label
        dst = package / label
        if not src.exists():
            raise SystemExit(f"endpoint campaign dir missing: {src}")
        for name in copies:
            if not (src / name).exists():
                raise SystemExit(f"{label}/{name} missing in campaign")
            shutil.copy2(src / name, dst / name)
        audit["endpoints"][label] = {
            "endpoint_accepted": True,
            "status": "relaxed_and_verified",
            "vacancy_site_in_perfect": audit["endpoints"][label]["vacancy_site_in_perfect"],
            "energy_eV": row["energy_eV"],
            "NELECT": row["NELECT"],
            "charge_e": row["charge_e"],
            "max_force_eV_A": row["max_force_eV_A"],
            "CONTCAR_sha256": sha(dst / "CONTCAR"),
            "vasprun_sha256": sha(dst / "vasprun.xml"),
            "stress_VASP_compressive_GPa": row.get("stress_VASP_compressive_GPa"),
            "source_endpoint_result": str(out / "result.json"),
        }
    audit["ready_for_pilot_NEB"] = True
    audit["finalized_utc"] = datetime.now(timezone.utc).isoformat()
    (package / "audit.json").write_text(json.dumps(audit, indent=2, allow_nan=False))

    files = {}
    for label in ["initial", "final"]:
        for name in copies:
            files[f"{label}/{name}"] = sha(package / label / name)
    files["audit.json"] = sha(package / "audit.json")
    manifest["files"] = files
    meta["endpoint_relaxation_completed_utc"] = audit["finalized_utc"]
    (package / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False))

    cmd = [
        sys.executable, str(root / "scripts/queue_charged_NEB_driver_v1.py"),
        "--project", str(root), "--job", args.neb_job, "--package", args.package,
        "--gpu", str(args.gpu), "--host-kind", "p40",
        "--ediff", str(args.ediff), "--climb-fmax", str(args.climb_fmax),
    ]
    print("launching NEB driver: " + " ".join(cmd))
    subprocess.run(cmd, check=True)


if __name__ == "__main__":
    main()
