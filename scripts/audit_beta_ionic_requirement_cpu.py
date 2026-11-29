"""Join collected scenario outputs to the frozen inputs and Slurm accounting."""

import argparse
import hashlib
import json
import math
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
CASE = "beta_ionic_requirement_cpu_v1"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("receipts", type=Path)
    p.add_argument("accounting", type=Path)
    p.add_argument("--refined", action="store_true")
    args = p.parse_args()
    case_name = "beta_ionic_requirement_cpu_grid_v2" if args.refined else CASE
    destination = ROOT / "results" / case_name
    manifest = (ROOT / "deployment" / case_name / "manifest.json").read_bytes()
    cfg = json.loads(manifest)
    digest = hashlib.sha256(manifest).hexdigest()
    submit = json.loads((ROOT / "results" / (case_name + "_submission.json")).read_bytes())
    if digest != submit["manifest_sha256"]:
        raise ValueError("Frozen numerical setup changed")
    prior = None
    if args.refined:
        source = (ROOT / "results" / CASE / "analysis.json").read_bytes()
        if hashlib.sha256(source).hexdigest() != cfg["source_initial_grid_audit_sha256"]:
            raise ValueError("Refined run no longer matches baseline")
        prior = {r["candidate"]: r for r in json.loads(source)["cases"]}
    schedule = {}
    for row in args.accounting.read_text(encoding="utf-8-sig").splitlines():
        match = re.fullmatch(rf"{submit['job']}_(\d+)\|(\d+)\|COMPLETED\|0:0\|([^|]+)", row)
        if match:
            index, job, node = match.groups()
            schedule[int(index)] = (int(job), node)
    if set(schedule) != set(range(len(cfg["cases"]))):
        raise ValueError("Expected all five successful Slurm children")
    rows = []
    budget = cfg["conditions"]["film_budget_ohm_cm2"]
    for i, case in enumerate(cfg["cases"]):
        job, node = schedule[i]
        payload = (args.receipts / f"job{job}.json").read_bytes()
        raw = json.loads(payload)
        if ((raw["job"], raw["array_task"], raw["case"]) != (job, i, case["id"])
                or raw["properties_admitted"] or raw["frozen_manifest_sha256"] != digest):
            raise ValueError("Raw scenario result differs from its job or manifest")
        treatment = {(r["inner_grid"], r["outer_sigma_S_cm"], r["local_ASR_each_beta_contact_ohm_cm2"]): r
                     for r in raw["rows"]}
        expected = {(grid, outer, local) for grid in cfg.get("inner_grids", (16, 32))
                    for outer in cfg.get("outer_values", (1e-6, 2e-6))
                    for local in cfg.get("contact_values", (0., .05, .1, .15))}
        if len(raw["rows"]) != len(expected) or set(treatment) != expected:
            raise ValueError("Missing or duplicate treatment")
        for (grid, outer, local), r in treatment.items():
            a, b = r["film_ASR_at_bracket_ohm_cm2"]
            baseline = r["film_ASR_at_beta_baseline_ohm_cm2"]
            if not all(math.isfinite(x) for x in (a, b, baseline)) or not b <= baseline <= a:
                raise ValueError("Baseline is outside the monotone conductivity bracket")
            if r["meets_budget_at_beta_baseline"] != (baseline <= budget):
                raise ValueError("Baseline classification differs")
            limit = r["beta_sigma_threshold_S_cm"]
            if limit is not None:
                low, high = r["beta_sigma_bracket_S_cm"]
                if not low < limit <= high or not b <= budget < a or (
                    (limit <= case["beta_baseline_ionic_sigma_S_cm"]) != r["meets_budget_at_beta_baseline"]
                ):
                    raise ValueError("Crossing disagrees with the DFT-independent scenario bracket")
            if outer == 1e-6 and baseline < treatment[grid, 2e-6, local]["film_ASR_at_beta_baseline_ohm_cm2"]:
                raise ValueError("Increasing outer conductivity increased resistance")
        result = dict(candidate=case["id"], source_job=job, node=node, raw_sha256=hashlib.sha256(payload).hexdigest(),
                      treatments=raw["rows"])
        if prior:
            result["matched_baseline_grid"] = [
                r for r in prior[case["id"]]["treatments"]
                if (r["outer_sigma_S_cm"], r["local_ASR_each_beta_contact_ohm_cm2"]) in
                {(outer, local) for _, outer, local in expected}
            ]
        rows.append(result)
    report = dict(scope=cfg["scope"], source_array=submit["job"], source_joint_sha256=cfg["source_joint_sha256"],
                  frozen_manifest_sha256=digest, film_ASR_budget_ohm_cm2=budget, cases=rows,
                  independently_validated_bulk_beta_conductivity_S_cm=None, qualified_candidates=[])
    destination.mkdir(exist_ok=True)
    (destination / "analysis.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    grid = max(cfg.get("inner_grids", (16, 32)))
    for case in rows:
        row = next(r for r in case["treatments"] if
                   (r["inner_grid"], r["outer_sigma_S_cm"], r["local_ASR_each_beta_contact_ohm_cm2"]) == (grid, 1e-6, .1))
        print(case["candidate"], row["beta_sigma_threshold_S_cm"])


if __name__ == "__main__":
    main()
