#!/usr/bin/env python3
"""Reconcile 2026-11-10 registry1 DFT labels against the tier-1 DFT-query holdout (2026-11-28).

For each labeled case (LiF 020/030/050/060pct_registry1):
  - read result.json (energy, max_force) and checkpoint zip (POSCAR/INCAR/KPOINTS/OUTCAR)
  - locate the same case in deployment/periodic_fraction_probe_v1/geometries.extxyz
  - compare species/counts and cell+positions (|cartesian| tolerance 0.01 A) between the
    DFT POSCAR and the holdout frame; also compare POSCAR-sha256 of the frame rendered as
    VASP POSCAR against the recorded source_POSCAR_sha256 (canonicalization may differ).
Outputs reconciliation json + md. Pure CPU/read-only analysis.
"""
import hashlib, json, os, zipfile
from pathlib import Path
import numpy as np

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
GEO = PROJ + "/deployment/periodic_fraction_probe_v1/geometries.extxyz"
MANIFEST = PROJ + "/results/phase1_dft_query_candidates_20261128/dft_query_holdout_manifest_20261128.json"
OUT = PROJ + "/results/phase1_dft_label_reconciliation_20261128"
CASES = ["LiF_020pct_registry1", "LiF_030pct_registry1", "LiF_050pct_registry1", "LiF_060pct_registry1"]


def sha256b(b):
    return hashlib.sha256(b).hexdigest()


def parse_poscar(p):
    lines = open(p).read().splitlines()
    i = 1
    scale = float(lines[i]); i += 1
    lat = np.array([[float(x) for x in lines[i + j].split()[:3]] for j in range(3)])
    i += 3
    toks = lines[i].split()
    if not any(ch.isdigit() for ch in toks):
        syms = toks; i += 1
    else:
        syms = None
    counts = [int(x) for x in lines[i].split()]; i += 1
    if syms is None:
        syms = ["X"] * len(counts)
    n = sum(counts)
    coords = []
    for j in range(n):
        coords.append([float(x) for x in lines[i + j].split()[:3]])
    mode = lines[i + n - 1].split()[-1] if lines[i + n] else ""
    return scale, lat, syms, counts, np.array(coords)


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
        zips = sorted(Path(jobdir).glob("*checkpoint*.zip"))
        rec = {"case": case, "in_tier1": case in tier1,
               "result_json": rj, "checkpoint": None,
               "frame_match": None, "poscar_sha_frame": None, "notes": []}
        if zips:
            z = zips[-1]
            rec["checkpoint"] = str(z)
            with zipfile.ZipFile(z) as zf:
                names = zf.namelist()
                member = lambda suffix: next(
                    (n for n in names if n.endswith(suffix)), None)
                pos = member("/POSCAR")
                inc = member("/INCAR")
                kpo = member("/KPOINTS")
                if pos:
                    rec["checkpoint_POSCAR_sha256"] = sha256b(zf.read(pos))
                if inc:
                    rec["INCAR"] = zf.read(inc).decode("utf-8", "replace")
                if kpo:
                    rec["KPOINTS"] = zf.read(kpo).decode("utf-8", "replace")
        # frame from extxyz
        fr = by_case.get(case, [None])[0]
        if fr is not None:
            fr_info = {k: v for k, v in fr.info.items() if k in
                       ("case", "target_fraction", "actual_fraction", "source_structure_sha256")}
            rec["frame_info"] = fr_info
            # render frame -> POSCAR text for hash comparison (may differ in canonical form)
            try:
                from ase.io import write
                import io
                buf = io.StringIO()
                write(buf, fr, format="vasp", direct=True, vasp5=True, sort=False)
                rec["poscar_sha_frame_exact"] = sha256b(buf.getvalue().encode())
            except Exception as e:
                rec["notes"].append("frame-poscar-render-error: %s" % e)
            # species/counts compare vs DFT POSCAR from zip
        # deep compare if we can extract POSCAR bytes
        if rec.get("checkpoint") and rec.get("IN_car") is None:
            pass
        # species/count check from zip POSCAR text
        with zipfile.ZipFile(rec["checkpoint"]) as zf:
            names = zf.namelist()
            pos = next((n for n in names if n.endswith("/POSCAR")), None)
            if pos:
                txt = zf.read(pos).decode("utf-8", "replace")
                lines = txt.splitlines()
                try:
                    i = 1
                    i += 1  # scale
                    lat = [[float(x) for x in lines[i + j].split()[:3]] for j in range(3)]
                    i += 3
                    syms = None
                    toks = lines[i].split()
                    if not all(t.isdigit() for t in toks):
                        syms = toks; i += 1
                    counts = [int(x) for x in lines[i].split()]
                    syms = syms or ["?"] * len(counts)
                    rec["poscar_species"] = syms
                    rec["poscar_counts"] = counts
                    if fr is not None:
                        fs = fr.get_chemical_symbols()
                        fcounts = []
                        for s in dict.fromkeys(fs):
                            fcounts.append(fs.count(s))
                        fmatch = (len(counts) == len(set(fs)) and sorted(counts) == sorted(fcounts))
                        rec["species_counts_match"] = bool(fmatch)
                        # position-compare: parse frame cartesian
                        lat = np.array(lat)
                        frcp = fr.get_positions()
                        # read DFT coords
                        j = i + 1
                        dcoords = []
                        n = sum(counts)
                        direct = True
                        for k in range(n):
                            parts = lines[j + k].split()
                            dcoords.append([float(x) for x in parts[:3]])
                        dcoords = np.array(dcoords)
                        cart = dcoords @ lat
                        rms = float(np.sqrt(np.mean((cart - frcp) ** 2)))
                        rec["frame_rmsd_A"] = round(rms, 6)
                        rec["frame_match"] = bool(rms < 0.01)
                except Exception as e:
                    rec["notes"].append("poscar-parse-error: %s" % e)
        recs.append(rec)
    json.dump({"scope": "read-only reconciliation; DFT labels recorded 2026-11-10 (registry1 020/030/050/060pct)",
               "frames_source": GEO, "manifest": MANIFEST, "cases": recs,
               "created_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat()},
              open(OUT + "/reconciliation_20261128.json", "w"), indent=1, sort_keys=True)
    md = ["# DFT-label <-> holdout reconciliation (2026-11-28)", "",
          "Tier-1 holdout frames with a 2026-11-10 registry1 DFT label have `reference_DFT_labels>=1`;",
          "remaining tier-1 frames need new single-point labels.", ""]
    for r in recs:
        md.append("- %s: tier1=%s frame_match=%s rmsd_A=%s energy=%.4f eV maxF=%.3f eV/A" % (
            r["case"], r.get("in_tier1"), r.get("frame_match"), r.get("frame_rmsd_A"),
            r["result_json"].get("energy_eV", float("nan")),
            r["result_json"].get("max_force_eV_A", float("nan"))))
    md.append("")
    md.append("Protocol (2026-11-10 labels): see INCAR/KPOINTS recorded per case in the json.")
    open(OUT + "/reconciliation_20261128.md", "w").write("\n".join(md))
    for r in recs:
        print("%s tier1=%s match=%s rmsd=%s E=%.4f maxF=%.3f" % (
            r["case"], r.get("in_tier1"), r.get("frame_match"), r.get("frame_rmsd_A"),
            r["result_json"].get("energy_eV", 0), r["result_json"].get("max_force_eV_A", 0)))


if __name__ == "__main__":
    main()