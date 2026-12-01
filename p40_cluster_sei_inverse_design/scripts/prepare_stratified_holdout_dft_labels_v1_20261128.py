#!/usr/bin/env python3
"""Stage fresh GPU single-point DFT labels for the STRATIFIED (tier-2) holdout frames (2026-11-28).

Tier-2 = stratified_two_per_registry from the 2026-11-28 holdout manifest (2 frames per registry,
preferring mean_pair_MAE desc, atoms asc). Registry1 picks (030/020) already overlap tier-1 and are
staged in deployment/phase1_holdout_dft_labels_prep_20261128; this job stages the remaining 4:
LiF_020pct_registry0, LiF_030pct_registry0, LiF_020pct_registry2, LiF_030pct_registry2.
Same 2026-11-10 single-point protocol and POTCAR stack as tier-1. Pure CPU/read-only prep + verify.
"""
import hashlib, json, os, shutil
from pathlib import Path
import numpy as np

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
GEO = PROJ + "/deployment/periodic_fraction_probe_v1/geometries.extxyz"
OUT = PROJ + "/deployment/phase1_stratified_holdout_dft_labels_prep_20261128"
TEMPLATE_INCAR = PROJ + "/dft_query_bundle_20261105/P40_v1_20261110/LiF_020pct_registry1/INCAR"
TEMPLATE_KPOINTS = PROJ + "/dft_query_bundle_20261105/P40_v1_20261110/LiF_020pct_registry1/KPOINTS"
TEMPLATE_POTCAR = PROJ + "/dft_query_bundle_20261105/P40_v1_20261110/LiF_020pct_registry1/POTCAR"
MANIFEST = PROJ + "/results/phase1_dft_query_candidates_20261128/dft_query_holdout_manifest_20261128.json"
TIER1_PREP = PROJ + "/deployment/phase1_holdout_dft_labels_prep_20261128"
CASES = ["LiF_020pct_registry0", "LiF_030pct_registry0", "LiF_020pct_registry2", "LiF_030pct_registry2"]


def sha256f(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    from ase.io import read
    from ase.io import write
    frames = read(GEO, index=":")
    by_case = {}
    for at in frames:
        c = str(at.info.get("case", ""))
        by_case.setdefault(c, []).append(at)
    inc_sha = sha256f(TEMPLATE_INCAR)
    kpo_sha = sha256f(TEMPLATE_KPOINTS)
    pot_sha = sha256f(TEMPLATE_POTCAR)
    mf = json.load(open(MANIFEST))
    strat = {r["case"]: r for r in mf["stratified_two_per_registry"]}
    assert set(CASES) <= set(strat.keys()), (sorted(CASES), sorted(strat.keys()))
    missing = [c for c in CASES if not os.path.exists(os.path.join(TIER1_PREP, c))]
    assert missing == CASES, "tier-1 prep already contains: %s" % missing
    os.makedirs(OUT, exist_ok=True)
    recs = []
    for case in CASES:
        d = os.path.join(OUT, case)
        os.makedirs(d, exist_ok=True)
        fr = by_case[case][0]
        write(os.path.join(d, "POSCAR"), fr, format="vasp", direct=True, vasp5=True, sort=False)
        shutil.copy(TEMPLATE_INCAR, os.path.join(d, "INCAR"))
        shutil.copy(TEMPLATE_KPOINTS, os.path.join(d, "KPOINTS"))
        shutil.copy(TEMPLATE_POTCAR, os.path.join(d, "POTCAR"))
        pos = open(os.path.join(d, "POSCAR")).read().splitlines()
        syms_line = pos[5].split()
        fsym = fr.get_chemical_symbols()
        rec = {
            "case": case,
            "n_atoms": len(fr),
            "symbols": fr.get_chemical_formula(),
            "target_fraction": float(fr.info["target_fraction"]),
            "actual_fraction": float(fr.info["actual_fraction"]),
            "source_sha256": fr.info.get("source_sha256"),
            "manifest_source_structure_sha256": strat[case]["source_structure_sha256"],
            "source_hash_ok": fr.info.get("source_sha256") == strat[case]["source_structure_sha256"],
            "mean_pair_MAE_eV_A": strat[case]["mean_pair_MAE_eV_A"],
            "disagreement_rank": strat[case]["disagreement_rank"],
            "cell": [round(float(x), 6) for x in fr.cell.lengths()],
            "species_line": syms_line,
            "species_line_matches_first_appearance": (syms_line == list(dict.fromkeys(fsym))),
            "files": {f: sha256f(os.path.join(d, f)) for f in ("POSCAR", "INCAR", "KPOINTS", "POTCAR")},
        }
        recs.append(rec)
    n_ok = sum(1 for r in recs if r["source_hash_ok"] and r["species_line_matches_first_appearance"]
               and r["files"]["INCAR"] == inc_sha and r["files"]["KPOINTS"] == kpo_sha
               and r["files"]["POTCAR"] == pot_sha)
    vfile = PROJ + "/results/phase1_stratified_holdout_dft_labels_prep_20261128_verify.json"
    os.makedirs(os.path.dirname(vfile), exist_ok=True)
    json.dump({"deployment": OUT, "template_sha256": {"INCAR": inc_sha, "KPOINTS": kpo_sha, "POTCAR": pot_sha},
               "cases": recs, "n_cases": len(recs), "n_verified": n_ok,
               "overlap_with_tier1": ["LiF_030pct_registry1", "LiF_020pct_registry1"],
               "BAD": [r["case"] for r in recs if not (
                   r["source_hash_ok"] and r["species_line_matches_first_appearance"]
                   and r["files"]["INCAR"] == inc_sha and r["files"]["KPOINTS"] == kpo_sha
                   and r["files"]["POTCAR"] == pot_sha)],
               "created_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat()},
              open(vfile, "w"), indent=1, sort_keys=True)
    for r in recs:
        print(r["case"], r["n_atoms"], r["symbols"], "sha_ok", r["source_hash_ok"],
              "species_ok", r["species_line_matches_first_appearance"], "MAE", r["mean_pair_MAE_eV_A"])
    if n_ok != len(recs):
        raise SystemExit("VERIFICATION FAILED for %s" % json.dumps(
            [r["case"] for r in recs if not (
                r["source_hash_ok"] and r["species_line_matches_first_appearance"]
                and r["files"]["INCAR"] == inc_sha and r["files"]["KPOINTS"] == kpo_sha
                and r["files"]["POTCAR"] == pot_sha)]))
    print("ALL_OK n_verified=%d" % len(recs))


if __name__ == "__main__":
    main()

