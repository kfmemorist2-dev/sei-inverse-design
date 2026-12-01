#!/usr/bin/env python3
"""Reconcile 2026-11-10 registry1 DFT labels against the tier-1 DFT-query holdout (2026-11-28), v2.

v2 fix: label artifacts live in result.json["raw_dir"] under dft_query_bundle_20261105/P40_v1_20261110/
(no checkpoint zips in queue/ job dirs). Reads POSCAR/INCAR/KPOINTS/OUTCAR directly from raw_dir
and compares species/counts and cartesian positions (RMSD) against the holdout frame from
deployment/periodic_fraction_probe_v1/geometries.extxyz. Pure CPU/read-only.
"""
import hashlib, json, os
from pathlib import Path
import numpy as np

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
GEO = PROJ + "/deployment/periodic_fraction_probe_v1/geometries.extxyz"
MANIFEST = PROJ + "/results/phase1_dft_query_candidates_20261128/dft_query_holdout_manifest_20261128.json"
OUT = PROJ + "/results/phase1_dft_label_reconciliation_20261128"
CASES = ["LiF_020pct_registry1", "LiF_030pct_registry1", "LiF_050pct_registry1", "LiF_060pct_registry1"]


def sha256f(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def parse_poscar_text(txt):
    """Parse VASP5 POSCAR; supports 'Direct'/'Cartesian' marker after counts line."""
    lines = txt.splitlines()
    i = 1
    scale = float(lines[i]); i += 1
    lat = np.array([[float(x) for x in lines[i + j].split()[:3]] for j in range(3)]); i += 3
    toks = lines[i].split()
    if not all(t.isdigit() for t in toks):
        syms = toks; i += 1
    else:
        syms = None
    counts = [int(x) for x in lines[i].split()]; i += 1
    if syms is None:
        syms = ["X"] * len(counts)
    mode = "direct"
    if i < len(lines):
        s = lines[i].strip().lower()
        if s.startswith("selective"):
            i += 1
            if i < len(lines):
                s2 = lines[i].strip().lower()
                if s2.startswith("cart"):
                    mode = "cartesian"
                i += 1
        elif s.startswith(("direct", "cart")):
            mode = "direct" if s.startswith("direct") else "cartesian"
            i += 1
    n = sum(counts)
    coords = []
    for j in range(n):
        coords.append([float(x) for x in lines[i + j].split()[:3]])
    return scale, lat, syms, counts, np.array(coords), mode


def poscar_cart(poscar_file):
    txt = open(poscar_file).read()
    scale, lat, syms, counts, coords, mode = parse_poscar_text(txt)
    if mode == "cartesian":
        cart = coords
    else:
        cart = coords @ lat
    return syms, counts, cart


def main():
    os.makedirs(OUT, exist_ok=True)
    from ase.io import read
    frames = read(GEO, index=":")
    by_case = {}
    for at in frames:
        c = str(at.info.get("case", ""))
        by_case.setdefault(c, []).append(at)
    mf = json.load(open(MANIFEST))
    tier1 = {r["case"]: r for r in mf["tier1_by_disagreement"]}
    recs = []
    for case in CASES:
        jobdir = os.path.join(PROJ, "queue", case + "_P40_v1_20261110")
        rj = json.load(open(os.path.join(jobdir, "result.json")))
        raw = rj.get("raw_dir")
        rec = {"case": case, "in_tier1": case in tier1,
               "result_json_subset": {k: rj.get(k) for k in
                   ("energy_eV", "max_force_eV_A", "max_abs_force_component_eV_A",
                    "max_stress_component_GPa", "NELECT", "charge_e", "status",
                    "source_POSCAR_sha256", "INCAR_sha256", "OUTCAR_sha256", "raw_dir")},
               "notes": []}
        if not raw or not os.path.isdir(raw):
            rec["notes"].append("raw_dir missing: %s" % raw)
            recs.append(rec)
            continue
        for f in ("POSCAR", "INCAR", "KPOINTS", "POTCAR", "OUTCAR"):
            p = os.path.join(raw, f)
            if os.path.exists(p):
                rec[f + "_sha256"] = sha256f(p)
        bsrc = os.path.join(PROJ, "dft_query_bundle_20261105", "POSCAR_" + case)
        if os.path.exists(bsrc):
            rec["bundle_source_POSCAR_sha256"] = sha256f(bsrc)
            rec["raw_POSCAR_equals_bundle_source"] = (
                rec.get("POSCAR_sha256") == rec["bundle_source_POSCAR_sha256"])
        for f in ("INCAR", "KPOINTS"):
            p = os.path.join(raw, f)
            if os.path.exists(p):
                rec[f] = open(p).read()
        fr = by_case.get(case, [None])[0]
        man = tier1.get(case, {})
        if fr is not None:
            rec["frame_info"] = {
                "case": fr.info.get("case"),
                "target_fraction": float(fr.info["target_fraction"]),
                "actual_fraction": float(fr.info["actual_fraction"]),
                "source_sha256": fr.info.get("source_sha256"),
                "periodic_unlike_interfaces": int(fr.info.get("periodic_unlike_interfaces", -1)),
            }
            rec["manifest_source_structure_sha256"] = man.get("source_structure_sha256")
            rec["frame_source_sha_matches_manifest"] = (
                fr.info.get("source_sha256") == man.get("source_structure_sha256"))
        try:
            syms, counts, dcart = poscar_cart(os.path.join(raw, "POSCAR"))
            rec["poscar_species"] = syms
            rec["poscar_counts"] = counts
            if fr is not None:
                fs = fr.get_chemical_symbols()
                fcounts = [fs.count(s) for s in dict.fromkeys(fs)]
                rec["species_counts_match"] = bool(
                    len(counts) == len(set(fs)) and sorted(counts) == sorted(fcounts))
                frc = fr.get_positions()
                if dcart.shape == frc.shape:
                    rms = float(np.sqrt(np.mean(np.sum((dcart - frc) ** 2, axis=1))))
                    rec["frame_rmsd_A"] = round(rms, 6)
                    rec["frame_match"] = bool(rms < 0.01)
                else:
                    rec["notes"].append("shape mismatch: poscar=%s frame=%s" % (dcart.shape, frc.shape))
        except Exception as e:
            rec["notes"].append("poscar-parse-error: %s" % e)
        op = os.path.join(raw, "OUTCAR")
        if os.path.exists(op):
            last = None
            for line in open(op):
                if "free  energy   TOTEN" in line:
                    try:
                        last = float(line.split()[-2])
                    except Exception:
                        pass
            rec["OUTCAR_toten_eV"] = last
            rec["OUTCAR_toten_matches_result"] = (
                last is not None and abs(last - rj.get("energy_eV", 1e9)) < 1e-4)
        recs.append(rec)
    json.dump({"scope": "read-only reconciliation; DFT labels recorded 2026-11-10 (registry1 020/030/050/060pct)",
               "frames_source": GEO, "manifest": MANIFEST, "cases": recs,
               "summary": {
                   "n_labeled_matching_frames": sum(1 for r in recs if r.get("frame_match")),
                   "n_species_match": sum(1 for r in recs if r.get("species_counts_match")),
               },
               "created_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat()},
              open(OUT + "/reconciliation_20261128.json", "w"), indent=1, sort_keys=True)
    md = ["# DFT-label <-> holdout reconciliation (2026-11-28, v2 raw-dir)", "",
          "Tier-1 holdout frames with a 2026-11-10 registry1 DFT label have `reference_DFT_labels>=1`;",
          "remaining tier-1 frames (010pct_registry1, 040pct_registry1) need new single-point labels.",
          "", "| case | in_tier1 | species_match | frame_match | rmsd_A | energy_eV | maxF eV/A | src_sha_ok |", "|---|---|---|---|---|---|---|---|"]
    for r in recs:
        md.append("| %s | %s | %s | %s | %s | %.4f | %.3f | %s |" % (
            r["case"], r.get("in_tier1"), r.get("species_counts_match"), r.get("frame_match"),
            r.get("frame_rmsd_A"), r["result_json_subset"]["energy_eV"],
            r["result_json_subset"]["max_force_eV_A"], r.get("frame_source_sha_matches_manifest")))
    md.append("")
    md.append("Protocol (2026-11-10 labels): single-point NSW=0, EDIFF=1e-07, ENCUT=1050, GGA=Pe, "
              "ISMEAR=0 SIGMA=0.05, ISYM=0, LREAL=False (see INCAR/KPOINTS recorded per case in json).")
    open(OUT + "/reconciliation_20261128.md", "w").write("\n".join(md))
    for r in recs:
        print("%s tier1=%s spmatch=%s match=%s rmsd=%s E=%.4f maxF=%.3f srcsha_ok=%s" % (
            r["case"], r.get("in_tier1"), r.get("species_counts_match"), r.get("frame_match"),
            r.get("frame_rmsd_A"), r["result_json_subset"]["energy_eV"],
            r["result_json_subset"]["max_force_eV_A"], r.get("frame_source_sha_matches_manifest")))


if __name__ == "__main__":
    main()
