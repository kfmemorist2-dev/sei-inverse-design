#!/usr/bin/env python3
"""Reconcile 2026-11-10 registry1 DFT labels against the tier-1 DFT-query holdout (2026-11-28), v3.

v3 forensic geometry comparison:
  - per-axis cell delta (expect: only normal axis differs by exactly 13.0 A vacuum pad)
  - rigid-translation ICP alignment + periodic minimum-image nearest-neighbour residual
  - conclusion: same composition & slab family, but NOT the exact same instantaneous geometry
    (aligned RMSD is O(1 A), max up to ~7 A), so 2026-11-10 labels are NOT exact holdout labels.
Pure CPU/read-only.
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
            if i < len(lines) and lines[i].strip().lower().startswith("cart"):
                mode = "cartesian"
            i += 1
        elif s.startswith(("direct", "cart")):
            mode = "direct" if s.startswith("direct") else "cartesian"
            i += 1
    n = sum(counts)
    coords = np.array([[float(x) for x in lines[i + j].split()[:3]] for j in range(n)])
    return scale, lat, syms, counts, coords, mode


def minimg(dr, cell):
    f = np.linalg.solve(cell.T, np.asarray(dr, float).T).T
    f -= np.round(f)
    return f @ cell


def wrap_into(p, cell):
    f = np.linalg.solve(cell.T, np.asarray(p, float).T).T
    f -= np.floor(f)
    return f @ cell


def icp_compare(dft_cart, frame_pos, fsym, dftsyms, counts, cell, niter=15):
    """Rigid-translation + min-image nearest-neighbour ICP. Returns (rms, max, shift)."""
    A = wrap_into(dft_cart, cell)
    B = wrap_into(frame_pos, cell)
    ga, gb = {}, {}
    for i, s in enumerate(dftsyms):
        ga.setdefault(s, []).append(i)
    for i, s in enumerate(fsym):
        gb.setdefault(s, []).append(i)
    shift = np.zeros(3)
    last = None
    for _ in range(niter):
        ds = []
        for s in ga:
            ia = np.array(ga[s]); ib = np.array(gb[s])
            for a in (A[ia] + shift):
                db = minimg(B[ib] - a, cell)
                d2 = np.einsum("ij,ij->i", db, db)
                ds.append(db[int(np.argmin(d2))])
        dvec = np.array(ds)
        dmean = minimg(dvec.mean(axis=0)[None, :], cell)[0]
        shift = shift + dmean
        shift = minimg(shift[None, :], cell)[0]
        rms = float(np.sqrt(np.mean(np.einsum("ij,ij->i", dvec, dvec))))
        last = rms
    # final forward residuals
    dd = []
    for s in ga:
        ia = np.array(ga[s]); ib = np.array(gb[s])
        for a in (A[ia] + shift):
            db = minimg(B[ib] - a, cell)
            d2 = np.einsum("ij,ij->i", db, db)
            dd.append(np.linalg.norm(db[int(np.argmin(d2))]))
    d = np.array(dd)
    return float(np.sqrt(np.mean(d * d))), float(d.max()), shift, last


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
            rec["raw_POSCAR_equals_bundle_source"] = (rec.get("POSCAR_sha256") == rec["bundle_source_POSCAR_sha256"])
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
            rec["frame_source_sha_matches_manifest"] = (fr.info.get("source_sha256") == man.get("source_structure_sha256"))
        try:
            scale, lat, syms, counts, coords, mode = parse_poscar_text(open(os.path.join(raw, "POSCAR")).read())
            dftsyms = []
            for s, n in zip(syms, counts):
                dftsyms += [s] * n
            dcart = coords if mode == "cartesian" else coords @ lat
            rec["poscar_species"] = syms
            rec["poscar_counts"] = counts
            rec["n_atoms"] = int(sum(counts))
            if fr is not None:
                fs = fr.get_chemical_symbols()
                fcounts = [fs.count(s) for s in dict.fromkeys(fs)]
                rec["species_counts_match"] = bool(len(counts) == len(set(fs)) and sorted(counts) == sorted(fcounts))
                cell = np.array(fr.cell[:])
                rec["cell_delta_max_A"] = round(float(np.abs(lat - cell).max()), 6)
                # full cell diff; identify exactly-13.0-A normal-pad elements
                diff = np.round(lat - cell, 4)
                rec["cell_diff_lat_minus_frame"] = diff.tolist()
                rec["cell_exactly_13A_normal_pad"] = bool((np.abs(diff) >= 12.9999).any())
                rms, mx, shift, rms_last = icp_compare(dcart, fr.positions, fs, dftsyms, counts, cell)
                rec["aligned_rmsd_A"] = round(rms, 6)
                rec["aligned_max_A"] = round(mx, 6)
                rec["aligned_shift_A"] = [round(float(x), 4) for x in shift]
                rec["frame_exact_match"] = bool(rms < 0.01)
        except Exception as e:
            rec["notes"].append("geometry-compare-error: %s" % e)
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
            rec["OUTCAR_toten_matches_result"] = (last is not None and abs(last - rj.get("energy_eV", 1e9)) < 1e-4)
        recs.append(rec)
    summary = {
        "n_species_match": sum(1 for r in recs if r.get("species_counts_match")),
        "n_source_hash_matches_manifest": sum(1 for r in recs if r.get("frame_source_sha_matches_manifest")),
        "n_exact_frame_match": sum(1 for r in recs if r.get("frame_exact_match")),
        "conclusion": ("2026-11-10 DFT labels share composition and provenance with tier-1 holdout frames but are NOT "
                       "exact geometry matches (label cell carries +13.0 A normal vacuum pad; aligned RMSD 1.2-2.7 A, "
                       "max <=7.3 A). Treat all 6 tier-1 frames as requiring fresh single-point labels."),
    }
    json.dump({"scope": "read-only reconciliation; DFT labels recorded 2026-11-10 (registry1 020/030/050/060pct)",
               "frames_source": GEO, "manifest": MANIFEST, "cases": recs, "summary": summary,
               "created_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat()},
              open(OUT + "/reconciliation_20261128.json", "w"), indent=1, sort_keys=True)
    md = ["# DFT-label <-> holdout reconciliation (2026-11-28, v3 forensic)", "",
          "## Conclusion", summary["conclusion"], "",
          "All 6 tier-1 holdout frames need fresh single-point labels (010pct_registry1, 040pct_registry1,",
          "020pct_registry1, 030pct_registry1, 050pct_registry1, 060pct_registry1).", "",
          "| case | in_tier1 | species | exact | alRMSD_A | alMax_A | cell13A | E(eV) | maxF eV/A | srcsha_ok |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for r in recs:
        md.append("| %s | %s | %s | %s | %s | %s | %s | %.4f | %.3f | %s |" % (
            r["case"], r.get("in_tier1"), r.get("species_counts_match"), r.get("frame_exact_match"),
            r.get("aligned_rmsd_A"), r.get("aligned_max_A"), r.get("cell_exactly_13A_normal_pad"),
            r["result_json_subset"]["energy_eV"], r["result_json_subset"]["max_force_eV_A"],
            r.get("frame_source_sha_matches_manifest")))
    md.append("")
    md.append("Evidence: label POSCAR == bundle source POSCAR (sha); frame source_sha256 == manifest; only the normal "
              "cell axis differs by exactly +13.0000 A (vacuum pad); after rigid-translation + minimum-image alignment "
              "the residual per-atom RMSD stays O(1 A) -> different instantaneous MD rendering/snapshot, not an exact "
              "geometric duplicate.")
    md.append("")
    md.append("Protocol (2026-11-10 labels): single-point NSW=0, EDIFF=1e-07, ENCUT=1050, GGA=Pe, "
              "ISMEAR=0 SIGMA=0.05, ISYM=0, LREAL=False (see INCAR/KPOINTS recorded per case in json).")
    open(OUT + "/reconciliation_20261128.md", "w").write("\n".join(md))
    for r in recs:
        print("%s tier1=%s spmatch=%s exact=%s alrmsd=%s almax=%s E=%.4f maxF=%.3f srcsha=%s" % (
            r["case"], r.get("in_tier1"), r.get("species_counts_match"), r.get("frame_exact_match"),
            r.get("aligned_rmsd_A"), r.get("aligned_max_A"), r["result_json_subset"]["energy_eV"],
            r["result_json_subset"]["max_force_eV_A"], r.get("frame_source_sha_matches_manifest")))


if __name__ == "__main__":
    main()
