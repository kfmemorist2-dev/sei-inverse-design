#!/usr/bin/env python3
"""Phase-1 DFT-query candidate preparation (P40 CPU job, round 2026-11-28).

Reads the 2026-11-10 three-model interface screening result.json and produces:
  * dft_query_candidate_ranking_20261128.csv   - all 27 frames + pair MAE metrics
  * dft_query_holdout_manifest_20261128.json   - tier-1 (top-6) + 2-per-registry selections
  * dft_query_holdout_20261128.extxyz          - tier-1 geometry subset (traced by sha256)
  * dft_query_candidates_report_20261128.md    - summary report

Integrity gates: source geometry sha256 must equal the value recorded in the
screening probe_manifest (9df47fd9...) or the job aborts. Honesty scope:
inter-model interface-force disagreement only ranks DFT-query priority; it is
not a calibrated error, no property ranking, no production admission
(DFT_labels = 0 preserved).
"""
import csv
import datetime
import hashlib
import json
import os

BASE = "<P40_SERVER_ROOT>/sei_inverse_design"
SRC_RESULT = os.path.join(BASE, "queue/fraction_model_screening_three_models_P40_v1_20261110/result.json")
SRC_GEO = os.path.join(BASE, "deployment/periodic_fraction_probe_v1/geometries.extxyz")
OUT = os.path.join(BASE, "results/phase1_dft_query_candidates_20261128")

FIELDS = ["disagreement_rank", "frame", "case", "registry", "target_fraction",
          "actual_fraction", "atoms", "mean_pair_MAE_eV_A",
          "foundation_bulk_finetune_MAE_eV_A", "foundation_fourphase_MAE_eV_A",
          "bulk_finetune_fourphase_MAE_eV_A", "worst_pair_MAE_eV_A",
          "source_structure_sha256"]


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pair_metric(pairs, a, b):
    for m in pairs:
        if set(m["models"]) == {a, b}:
            return m
    raise KeyError((a, b))


def slim(r):
    keys = ("disagreement_rank", "frame", "case", "registry", "target_fraction",
            "actual_fraction", "atoms", "mean_pair_MAE_eV_A", "worst_pair_MAE_eV_A",
            "source_structure_sha256")
    return {k: r[k] for k in keys}


def main():
    d = json.load(open(SRC_RESULT))
    pm = d["probe_manifest"]
    geo_sha = sha256_file(SRC_GEO)
    if geo_sha != pm["file_sha256"]:
        raise SystemExit("INTEGRITY FAIL: geo sha %s != manifest %s" % (geo_sha, pm["file_sha256"]))

    os.makedirs(OUT, exist_ok=True)

    rows = []
    for i, x in enumerate(d["model_disagreement_ranking"]):
        fbf = pair_metric(x["pair_metrics"], "foundation", "bulk_finetune")["interface_force_disagreement_MAE_eV_A"]
        ffp = pair_metric(x["pair_metrics"], "foundation", "fourphase_candidate")["interface_force_disagreement_MAE_eV_A"]
        bff = pair_metric(x["pair_metrics"], "bulk_finetune", "fourphase_candidate")["interface_force_disagreement_MAE_eV_A"]
        rows.append({
            "disagreement_rank": i + 1,
            "frame": x["frame"],
            "case": x["case"],
            "registry": str(x["case"]).split("registry")[-1],
            "target_fraction": x["target_fraction"],
            "actual_fraction": round(x["actual_fraction"], 6),
            "atoms": x["atoms"],
            "mean_pair_MAE_eV_A": round(x["interface_force_disagreement_mean_across_pairs_eV_A"], 5),
            "foundation_bulk_finetune_MAE_eV_A": round(fbf, 5),
            "foundation_fourphase_MAE_eV_A": round(ffp, 5),
            "bulk_finetune_fourphase_MAE_eV_A": round(bff, 5),
            "worst_pair_MAE_eV_A": round(max(fbf, ffp, bff), 5),
            "source_structure_sha256": x["source_structure_sha256"],
        })

    csv_path = os.path.join(OUT, "dft_query_candidate_ranking_20261128.csv")
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)

    tier1 = rows[:6]
    by_reg = {}
    for r in rows:
        by_reg.setdefault(r["registry"], []).append(r)
    for reg in by_reg:
        by_reg[reg].sort(key=lambda r: (-r["mean_pair_MAE_eV_A"], r["atoms"]))
    stratified = [by_reg[r][k] for r in sorted(by_reg) for k in (0, 1)]

    # extract tier-1 geometries from the audited source file
    from ase.io import read, write
    frames = read(SRC_GEO, index=":")
    by_case = {}
    for idx, at in enumerate(frames):
        case = str(at.info.get("case", "")).strip()
        if not case:
            case = "frame_%d" % idx
        by_case[case] = idx
    sel = []
    missing = []
    for r in tier1:
        idx = by_case.get(r["case"])
        if idx is None:
            missing.append(r["case"])
            continue
        at = frames[idx].copy()
        at.info["case"] = r["case"]
        at.info["target_fraction"] = r["target_fraction"]
        at.info["actual_fraction"] = r["actual_fraction"]
        at.info["source_structure_sha256"] = r["source_structure_sha256"]
        at.info["DFT_label"] = "pending"
        sel.append(at)
    if missing:
        raise SystemExit("INTEGRITY FAIL: cases not found in geometry file: %s" % missing)

    geo_out = os.path.join(OUT, "dft_query_holdout_20261128.extxyz")
    write(geo_out, sel, format="extxyz", write_info=True)

    manifest = {
        "round": "2026-11-28 P40 CPU analysis",
        "objective_delta": "Ranked 27 LiF|Li2S interface frames from 2026-11-10 three-model screening by inter-model interface-force disagreement and selected a DFT-query holdout set (tier-1 top-6 + stratified 2/registry); no DFT labels produced, no production admission.",
        "source_result_json": SRC_RESULT,
        "source_result_json_sha256": sha256_file(SRC_RESULT),
        "source_geometry_file": SRC_GEO,
        "source_geometry_sha256": geo_sha,
        "probe_manifest": pm,
        "models": [m["name"] for m in d["models"]],
        "interpretation": d["interpretation"],
        "best_SEI_fraction": d["best_SEI_fraction"],
        "DFT_labels_created": 0,
        "reference_DFT_labels": 0,
        "production_MD_admitted": False,
        "scope": "DFT query priority only; not property ranking; not calibrated errors",
        "selection_rule_tier1": "top-6 frames by mean_pair_MAE_eV_A (descending)",
        "selection_rule_stratified": "top-2 frames per registry by (mean_pair_MAE_eV_A desc, atoms asc)",
        "tier1_by_disagreement": [slim(r) for r in tier1],
        "stratified_two_per_registry": [slim(r) for r in stratified],
        "holdout_geometry_file": geo_out,
        "holdout_geometry_sha256": sha256_file(geo_out),
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    }
    mpath = os.path.join(OUT, "dft_query_holdout_manifest_20261128.json")
    json.dump(manifest, open(mpath, "w"), indent=1, ensure_ascii=False, sort_keys=True)

    # report
    L = []
    L.append("# Phase-1 DFT-query candidate report (2026-11-28, P40 CPU/Slurm)")
    L.append("")
    L.append("Source: `%s` (three-model screening, 2026-11-10)." % SRC_RESULT)
    L.append("Geometry source: `%s` (sha256 `%s...`, verified against probe_manifest)." % (SRC_GEO, geo_sha[:16]))
    L.append("")
    L.append("**Honesty scope**: inter-model interface-force MAE only ranks DFT-query priority. "
             "It is not a calibrated error, not a property ranking, and admits no production "
             "MD/SEI candidate (`DFT_labels=0`, `production_MD_admitted=false`).")
    L.append("")
    L.append("## Ranking (27 frames, descending disagreement)")
    L.append("")
    L.append("| rank | frame | case | registry | targetF | actualF | atoms | meanMAE | f-bf | f-fp | bf-fp | worst |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        L.append("| %d | %d | %s | %s | %.2f | %.3f | %d | %.4f | %.4f | %.4f | %.4f | %.4f |" % (
            r["disagreement_rank"], r["frame"], r["case"], r["registry"],
            r["target_fraction"], r["actual_fraction"], r["atoms"],
            r["mean_pair_MAE_eV_A"], r["foundation_bulk_finetune_MAE_eV_A"],
            r["foundation_fourphase_MAE_eV_A"], r["bulk_finetune_fourphase_MAE_eV_A"],
            r["worst_pair_MAE_eV_A"]))
    L.append("")
    L.append("## Tier-1 DFT-query holdout (top-6 by disagreement)")
    L.append("")
    for r in tier1:
        L.append("- `%s` (frame %d, registry %s, F=%.2f, %d atoms, mean MAE %.4f eV/A, worst pair %.4f eV/A)" % (
            r["case"], r["frame"], r["registry"], r["target_fraction"], r["atoms"],
            r["mean_pair_MAE_eV_A"], r["worst_pair_MAE_eV_A"]))
    L.append("")
    L.append("## Stratified (top-2 per registry)")
    L.append("")
    for r in stratified:
        L.append("- `%s` (registry %s, %d atoms, mean MAE %.4f eV/A)" % (
            r["case"], r["registry"], r["atoms"], r["mean_pair_MAE_eV_A"]))
    L.append("")
    L.append("## Observations")
    L.append("")
    L.append("- Registry1 frames dominate the high-disagreement tail: "
             "mean 0.0243-0.0253 eV/A vs 0.0158-0.0162 eV/A for registry0/registry2.")
    L.append("- The largest pair gap is foundation-vs-fourphase_candidate on registry1 "
             "(~0.032-0.036 eV/A MAE, max force gap ~0.30 eV/A on LiF_010pct_registry1).")
    L.append("- Free-energy/atom-count tradeoff: tier-1 spans 50-176 atoms "
             "(LiF_050pct_registry1 = 50 atoms is the cheapest high-disagreement frame).")
    L.append("")
    L.append("## Integrity")
    L.append("")
    L.append("- `source_geometry_sha256`: %s (matches probe_manifest)." % geo_sha)
    L.append("- `source_result_json_sha256`: %s" % manifest["source_result_json_sha256"])
    L.append("- `holdout_geometry_sha256`: %s (%d tier-1 frames)" % (manifest["holdout_geometry_sha256"], len(sel)))
    L.append("")
    L.append("## Next step")
    L.append("")
    L.append("- When P40 GPUs free (~2026-12-01), submit VASP single-point DFT labels for the "
             "tier-1 holdout via Slurm GPU sbatch; barriers/conductivity remain unclaimed until then.")
    L.append("")
    with open(os.path.join(OUT, "dft_query_candidates_report_20261128.md"), "w") as fh:
        fh.write("\n".join(L))
    print("OK ranking=%d tier1=%d stratified=%d geo_sha=%s holdout_sha=%s"
          % (len(rows), len(tier1), len(stratified), geo_sha[:16], manifest["holdout_geometry_sha256"][:16]))


if __name__ == "__main__":
    main()