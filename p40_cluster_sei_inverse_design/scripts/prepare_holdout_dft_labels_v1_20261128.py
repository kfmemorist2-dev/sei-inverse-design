#!/usr/bin/env python3
"""Prepare fresh GPU single-point DFT label runs for ALL 6 tier-1 holdout frames (2026-11-28).

Reconcile audit (v3) proved the 2026-11-10 labels are NOT exact frame geometries, so each holdout
frame gets a fresh label using the 2026-11-10 single-point protocol (NSW=0, EDIFF=1e-7, ENCUT=1050,
GGA=Pe, ISMEAR=0 SIGMA=0.05, ISYM=0, LREAL=False, Gamma 6x4x1 k-mesh) and the same POTCAR stack
(Li_sv + S + F) as the bundle. Pure CPU/read-only prep + verification.
"""
import hashlib, json, os, shutil
from pathlib import Path
import numpy as np

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
GEO = PROJ + "/deployment/periodic_fraction_probe_v1/geometries.extxyz"
OUT = PROJ + "/deployment/phase1_holdout_dft_labels_prep_20261128"
TEMPLATE_INCAR = PROJ + "/dft_query_bundle_20261105/P40_v1_20261110/LiF_020pct_registry1/INCAR"
TEMPLATE_KPOINTS = PROJ + "/dft_query_bundle_20261105/P40_v1_20261110/LiF_020pct_registry1/KPOINTS"
TEMPLATE_POTCAR = PROJ + "/dft_query_bundle_20261105/P40_v1_20261110/LiF_020pct_registry1/POTCAR"
MANIFEST = PROJ + "/results/phase1_dft_query_candidates_20261128/dft_query_holdout_manifest_20261128.json"
CASES = ["LiF_010pct_registry1", "LiF_020pct_registry1", "LiF_030pct_registry1",
         "LiF_040pct_registry1", "LiF_050pct_registry1", "LiF_060pct_registry1"]


def sha256f(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    from ase.io import read
    frames = read(GEO, index=":")
    by_case = {}
    for at in frames:
        c = str(at.info.get("case", ""))
        by_case.setdefault(c, []).append(at)
    inc_text = open(TEMPLATE_INCAR).read()
    inc_sha = sha256f(TEMPLATE_INCAR)
    kpo_text = open(TEMPLATE_KPOINTS).read()
    kpo_sha = sha256f(TEMPLATE_KPOINTS)
    pot_sha = sha256f(TEMPLATE_POTCAR)
    mf = json.load(open(MANIFEST))
    tier1 = {r["case"]: r for r in mf["tier1_by_disagreement"]}
    assert set(CASES) == set(tier1.keys()), (set(CASES), set(tier1.keys()))
    os.makedirs(OUT, exist_ok=True)
    recs = []
    for case in CASES:
        d = os.path.join(OUT, case)
        os.makedirs(d, exist_ok=True)
        fr = by_case[case][0]
        fr.set_calculator(None)
        # keep original cell orientation; write VASP5 POSCAR preserving species order
        from ase.io import write
        write(os.path.join(d, "POSCAR"), fr, format="vasp", direct=True, vasp5=True, sort=False)
        shutil.copy(TEMPLATE_INCAR, os.path.join(d, "INCAR"))
        shutil.copy(TEMPLATE_KPOINTS, os.path.join(d, "KPOINTS"))
        shutil.copy(TEMPLATE_POTCAR, os.path.join(d, "POTCAR"))
        rec = {
            "case": case,
            "n_atoms": len(fr),
            "symbols": fr.get_chemical_formula(),
            "target_fraction": float(fr.info["target_fraction"]),
            "actual_fraction": float(fr.info["actual_fraction"]),
            "source_sha256": fr.info.get("source_sha256"),
            "manifest_source_structure_sha256": tier1[case].get("source_structure_sha256"),
            "source_hash_ok": fr.info.get("source_sha256") == tier1[case].get("source_structure_sha256"),
            "cell": [round(float(x), 6) for x in fr.cell.lengths()],
            "files": {f: sha256f(os.path.join(d, f)) for f in ("POSCAR", "INCAR", "KPOINTS", "POTCAR")},
            "protocol": "2026-11-10 single-point: NSW=0, EDIFF=1e-07, ENCUT=1050, GGA=Pe, "
                        "ISMEAR=0 SIGMA=0.05, ISYM=0, LREAL=False, Gamma 6x4x1 (from bundle INCAR/KPOINTS)",
        }
        # sanity: species order of rendered POSCAR vs first-appearance in frame
        pos = open(os.path.join(d, "POSCAR")).read().splitlines()
        syms_line = pos[5].split()
        fsym = fr.get_chemical_symbols()
        expected = list(dict.fromkeys(fsym))
        rec["species_line"] = syms_line
        rec["species_line_matches_first_appearance"] = (syms_line == expected)
        recs.append(rec)
    # verification
    n_ok = sum(1 for r in recs if r["source_hash_ok"] and r["species_line_matches_first_appearance"]
               and r["files"]["INCAR"] == inc_sha and r["files"]["KPOINTS"] == kpo_sha
               and r["files"]["POTCAR"] == pot_sha)
    vfile = PROJ + "/results/phase1_holdout_dft_labels_prep_20261128_verify.json"
    os.makedirs(os.path.dirname(vfile), exist_ok=True)
    json.dump({"deployment": OUT, "template_sha256": {"INCAR": inc_sha, "KPOINTS": kpo_sha, "POTCAR": pot_sha},
               "cases": recs, "n_cases": len(recs), "n_verified": n_ok,
               "BAD": [r["case"] for r in recs if not (
                   r["source_hash_ok"] and r["species_line_matches_first_appearance"]
                   and r["files"]["INCAR"] == inc_sha and r["files"]["KPOINTS"] == kpo_sha
                   and r["files"]["POTCAR"] == pot_sha)],
               "created_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat()},
              open(vfile, "w"), indent=1, sort_keys=True)
    print("n_cases", len(recs), "n_verified", n_ok)
    for r in recs:
        print(r["case"], r["n_atoms"], r["symbols"], "sha_ok", r["source_hash_ok"],
              "species_ok", r["species_line_matches_first_appearance"])
    if n_ok != len(recs):
        raise SystemExit("VERIFICATION FAILED: %s" % json.dumps(
            [r["case"] for r in recs if not (
                r["source_hash_ok"] and r["species_line_matches_first_appearance"]
                and r["files"]["INCAR"] == inc_sha and r["files"]["KPOINTS"] == kpo_sha
                and r["files"]["POTCAR"] == pot_sha)]))
    print("ALL_OK")


if __name__ == "__main__":
    main()
