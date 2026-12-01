#!/usr/bin/env python3
"""Build tier-2 (stratified) DFT-holdout manifest + archive prep (CPU analysis)."""
import hashlib, json, os

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
SRC = os.path.join(PROJ, "results/phase1_dft_query_candidates_20261128/dft_query_holdout_manifest_20261128.json")
OUT = os.path.join(PROJ, "results/phase1_dft_query_candidates_20261128/dft_query_stratified_holdout_manifest_20261128.json")
VERIFY = os.path.join(PROJ, "results/phase1_stratified_holdout_dft_labels_prep_20261128_verify.json")
TIER1_VERIFY = os.path.join(PROJ, "results/phase1_holdout_dft_labels_prep_20261128_verify.json")


def sha256f(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    mf = json.load(open(SRC))
    strat = mf["stratified_two_per_registry"]
    ver = json.load(open(VERIFY))
    t1ver = json.load(open(TIER1_VERIFY))
    staged_t2 = {r["case"]: True for r in ver["cases"] if r["source_hash_ok"]}
    staged_t1 = {r["case"]: True for r in t1ver["cases"] if r["source_hash_ok"]}
    for r in strat:
        c = r["case"]
        if c in staged_t1:
            r["label_staging"] = "tier1_deployment (overlap)"
        elif c in staged_t2:
            r["label_staging"] = "tier2_deployment"
        else:
            r["label_staging"] = "not_staged"
    doc = {
        "scope": "tier-2 stratified DFT-query holdout (complement to tier-1 top-6); staging info only, "
                 "no DFT labels produced yet, no production admission",
        "selection_rule": mf["selection_rule_stratified"],
        "source_geometry_file": mf["holdout_geometry_file"],
        "source_geometry_sha256": mf["holdout_geometry_sha256"],
        "reference_DFT_labels": 0,
        "labels_needed": len(strat),
        "entries": strat,
        "label_deployments": {
            "tier1": "deployment/phase1_holdout_dft_labels_prep_20261128",
            "tier2": "deployment/phase1_stratified_holdout_dft_labels_prep_20261128",
        },
        "tier2_verify": {
            "json": "results/phase1_stratified_holdout_dft_labels_prep_20261128_verify.json",
            "sha256": sha256f(VERIFY),
            "n_verified": ver["n_verified"],
        },
        "created_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(doc, open(OUT, "w"), indent=1, sort_keys=True)
    print("written", OUT)
    print("sha256", sha256f(OUT))
    for r in strat:
        print(r["case"], r["registry"], r["target_fraction"], r["atoms"], r["mean_pair_MAE_eV_A"], r["label_staging"])


if __name__ == "__main__":
    main()
