#!/usr/bin/env python3
"""Analyze elastic-convergence audit results (run after GPU VASP completes).
7 phases incl LiF (2026-11-28 extension).

For each phase and k-mesh: build the corrected-Voigt symmetrized C from the
strain-case OUTCARs, report diagonals + asym + Voigt-Reuss-Hill K/G,
and compare against the 5x5x5 pilot point (from the corrected reparse JSON) to
judge k-mesh convergence. Reads only; no VASP.
"""
import argparse, hashlib, json, os
from pathlib import Path
import numpy as np

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
POS_TO_VOIGT = [0, 1, 2, 5, 3, 4]
PHASES = ["Ag2S", "AgF", "Li2O", "Li2S", "Li3N", "Li3PO4", "LiF"]


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def last_stress(path):
    line = None
    with open(path, errors="ignore") as f:
        for row in f:
            if "  in kB " in row:
                line = row
    if line is None:
        raise ValueError("no stress in %s" % path)
    return [-0.1 * float(x) for x in line.split()[2:8]]


def K_G(C):
    S = np.linalg.inv(C)
    C3 = C[:3, :3]; S3 = S[:3, :3]
    Bv = (C3.trace() + 2 * (C3[0, 1] + C3[0, 2] + C3[1, 2])) / 9.0
    Br = 1.0 / (S3.trace() + 2 * (S3[0, 1] + S3[0, 2] + S3[1, 2]))
    Gv = (C3.trace() - (C3[0, 1] + C3[0, 2] + C3[1, 2])) / 15.0 \
        + (C[3, 3] + C[4, 4] + C[5, 5]) / 5.0
    Gr = 15.0 / (4 * S3.trace() - 4 * (S3[0, 1] + S3[0, 2] + S3[1, 2])
                + 3 * (S[3, 3] + S[4, 4] + S[5, 5]))
    return 0.5 * (Bv + Br), 0.5 * (Gv + Gr)


def parse_phase_mesh(block, mag):
    """block = dir containing strain_* case dirs; returns C (6x6) and case shas."""
    by_comp = {}
    for d in sorted(Path(block).iterdir()):
        if not d.is_dir() or not d.name.startswith("strain_"):
            continue
        p = d.name.split("_")
        comp, sign = int(p[2]), int(p[3])
        outcar = d / "OUTCAR"
        by_comp.setdefault(comp, {})[sign] = (
            last_stress(str(outcar)), sha256_file(str(outcar)))
    raw = np.zeros((6, 6))
    missing = [c for c in range(6) if c not in by_comp or set(by_comp[c]) != {1, -1}]
    if missing:
        raise ValueError("missing strain components %s in %s" % (missing, block))
    for comp in by_comp:
        (sp, shp), (sm, shm) = by_comp[comp][1], by_comp[comp][-1]
        for j in range(6):
            raw[comp, j] = (sp[j] - sm[j]) / (2.0 * mag)
    Cv = np.zeros((6, 6))
    for j in range(6):
        Cv[:, POS_TO_VOIGT[j]] = raw[:, j]
    asym = float(np.max(np.abs(Cv - Cv.T)))
    Csym = 0.5 * (Cv + Cv.T)
    shas = sorted([by_comp[c][s][1] for c in by_comp for s in (1, -1)])
    return Csym, asym, shas


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--deployment", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pilot-json", required=True)
    ap.add_argument("--magnitude", type=float, default=0.01)
    args = ap.parse_args()
    dep = Path(args.deployment)
    out = Path(args.out)
    os.makedirs(out, exist_ok=True)
    pilot = json.load(open(args.pilot_json))["phases"]
    rows = []
    full = {}
    for phase in PHASES:
        pdir = dep / phase
        if not pdir.is_dir():
            full[phase] = {"error": "missing"}
            continue
        phase_rows = []
        for mesh in sorted(d.name for d in pdir.iterdir() if d.is_dir() and d.name.startswith("mesh_")):
            block = pdir / mesh
            Csym, asym, shas = parse_phase_mesh(block, args.magnitude)
            K, G = K_G(Csym)
            row = {"phase": phase, "mesh": mesh, "C_Voigt_GPa": Csym.tolist(),
                   "asym_voigt_GPa": round(asym, 4), "K_VRH_GPa": round(float(K), 3),
                   "G_VRH_GPa": round(float(G), 3), "case_sha256": shas}
            phase_rows.append(row)
            rows.append(row)
        full[phase] = phase_rows
    # convergence table: 5x5x5 pilot (mag 0.01) vs audit meshes
    conv = []
    for r in rows:
        phase, mesh = r["phase"], r["mesh"]
        pilot_row = None
        for pr in pilot.get(phase, []):
            if abs(pr["magnitude"] - 0.01) < 1e-9:
                pilot_row = pr
                break
        dC_vs_pilot = None
        if pilot_row:
            dC_vs_pilot = float(np.max(np.abs(
                np.array(r["C_Voigt_GPa"]) - np.array(pilot_row["C_Voigt_GPa"]))))
        conv.append({"phase": phase, "mesh": mesh,
                     "dC_max_vs_5x5x5_pilot_GPa": (round(dC_vs_pilot, 4) if dC_vs_pilot is not None else None),
                     "asym_voigt_GPa": r["asym_voigt_GPa"]})
    with open(out / ("elastic_conv_audit_%s.json" % args.magnitude), "w") as f:
        json.dump({"scope": "frozen-ion elastic convergence audit (k-mesh 7/9 vs pilot 5; EDIFF 1e-8); "
                             "production admission requires this table + strain sanity",
                   "magnitude": args.magnitude, "phases": full, "convergence": conv},
                  open(out / "elastic_conv_audit.json", "w"), indent=1)
    md = ["# Elastic convergence audit (magnitude %.3f)" % args.magnitude, "",
          "| phase | mesh | asym_voigt | dC_vs_pilot5 | K | G |", "|---|---|---|---|---|---|"]
    for r in rows:
        c5 = next((c["dC_max_vs_5x5x5_pilot_GPa"] for c in conv
                   if c["phase"] == r["phase"] and c["mesh"] == r["mesh"]), None)
        md.append("| %s | %s | %.4f | %s | %.1f | %.1f |" % (
            r["phase"], r["mesh"], r["asym_voigt_GPa"], c5, r["K_VRH_GPa"], r["G_VRH_GPa"]))
    md.append("")
    print("\n".join(md))


if __name__ == "__main__":
    main()