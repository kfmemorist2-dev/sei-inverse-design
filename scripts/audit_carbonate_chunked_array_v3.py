"""Collect completed Slurm members and replay the homogeneous tight-force tensor."""
import argparse
import json
import subprocess
from pathlib import Path

import numpy as np

from audit_carbonate_chunked_pilot_v3 import ROOT, audit, source_preflight
from audit_gamma_all_closed_strains_v1 import independent_fit
from finite_strain_DFT_contract import fit

PILOT = ROOT / "results/carbonate_chunked_pilot_raw_evidence_v3/archive195760/collection_receipt.json"
SUBMISSION = ROOT / "results/carbonate_chunked_remaining_GPU_v3_submission.json"
REMOTE = "battery-server:<HPC_ROOT>/sei_inverse_design/bundles/carbonate_chunked_remaining_GPU_v3/"
DEST = ROOT / "results/carbonate_chunked_remaining_raw_evidence_v3"


def collect(row, array):
    alias, raw, state, code, node = row.split("|")
    index = int(alias.split("_")[1])
    if not raw.isdecimal() or state != "COMPLETED" or code != "0:0" or node not in array["eligible_nodes"]:
        raise ValueError("Exact successful GPU job accounting required")
    folder = DEST / ("job" + raw)
    folder.mkdir(parents=True, exist_ok=True)
    archive = folder / ("job" + raw + ".zip")
    receipt = archive.with_suffix(".json")
    for path in (receipt, archive):
        if not path.exists():
            pending = path.with_suffix(path.suffix + ".partial")
            subprocess.run(["scp", "-o", "BatchMode=yes", REMOTE + path.name, str(pending)], check=True)
            pending.replace(path)
    data = json.loads(receipt.read_bytes())
    if data["point"] != index or data["source_job"] != int(raw) or data["array_job"] != array["job"]:
        raise ValueError("Remote receipt belongs to another job")
    data.update(scheduler_row=row, scheduler_node=node, local_file=archive.relative_to(ROOT).as_posix())
    path = folder / "collection_receipt.json"
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError("Preserve previous result")
    array = json.loads(SUBMISSION.read_bytes())
    prepared = source_preflight()
    _, config, _ = prepared
    completed = [audit(PILOT, prepared=prepared)]
    scheduler = subprocess.check_output(["ssh", "-o", "BatchMode=yes", "battery-server",
        f"sacct -X -j {int(array['job'])} -n -P -o JobID,JobIDRaw,State,ExitCode,NodeList"], text=True)
    expected = {f"{array['job']}_{i}" for i in range(24) if i != 8}
    review = {}
    for row in scheduler.splitlines():
        fields = row.split("|")
        if len(fields) == 5 and fields[0] in expected and fields[2:4] == ["COMPLETED", "0:0"]:
            try:
                completed.append(audit(collect(row, array), prepared=prepared))
            except (ValueError, OSError, subprocess.CalledProcessError) as exc:
                review[fields[0]] = str(exc)
    by_index = {r["point"]["index"]: r for r in completed}
    if len(by_index) != len(completed):
        raise ValueError("Duplicate audited point")
    missing = sorted(set(range(24)) - by_index.keys())
    tensor = None
    if not missing:
        samples = [dict(index=i, deformation_gradient=r["point"]["deformation_gradient"],
                        Cauchy_tensile_GPa=r["final_reference"]["Cauchy_tensile_GPa"],
                        max_force_eV_A=r["final_reference"]["max_force_eV_A"])
                   for i, r in sorted(by_index.items())]
        tensor = fit(samples, config["force_limit_eV_A"], config["tensor_relative_range_limit"],
                     config["tensor_asymmetry_limit_GPa"], config["B_G_range_limit"])
        independent = independent_fit(samples, config["points"])
        if not (np.allclose(tensor["C_raw_GPa"], independent["full"], atol=1e-8, rtol=0)
                and np.allclose(tensor["C_half_range_raw_GPa"], independent["half"], atol=1e-8, rtol=0)):
            raise ValueError("Independent Green/PK2 tensor fit differs")
    result = dict(array_job=array["job"], package_manifest_sha256=array["package_manifest_sha256"],
                  scheduler_accounting=scheduler, missing_indices=missing, raw_points=completed,
                  members_requiring_review=review, tensor=tensor,
                  elastic_properties_admitted=bool(tensor and tensor["accepted"]),
                  full_phonon_stability_verified=False, tensor_cutoff_and_kpoint_sensitivity_verified=False,
                  multiobjective_ranking_admitted=False)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    print(json.dumps(dict(raw_points=len(completed), missing_indices=missing,
                          tensor_admitted=result["elastic_properties_admitted"])))


if __name__ == "__main__":
    main()
