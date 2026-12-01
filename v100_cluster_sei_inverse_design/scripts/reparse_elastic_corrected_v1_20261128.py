#!/usr/bin/env python3
"""Reparse 2026-11-06 frozen-ion DFT elastic pilots with corrected Voigt mapping.

The original parser stored C[strain_comp][vasp_stress_pos]. Strain comp order is
Voigt order (xx,yy,zz,yz,xz,xy) but the VASP stress line order is xx,yy,zz,xy,yz,zx,
so shear entries were placed at wrong (row,col) positions, inflating
max_asymmetry. This script remaps columns to Voigt order and symmetrizes, then
reports the physical C matrix per phase/magnitude plus strain-linearity noise
(|C(0.01)-C(0.005)|) and Voigt-Reuss-Hill K/G for sanity. No new DFT computed;
raw OUTCAR sha256 recorded/cross-checked.
"""
import csv, hashlib, json, os
from pathlib import Path
import numpy as np

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
DEP = os.path.join(PROJ, "deployment")
OUT = os.path.join(PROJ, "results", "phase1_elastic_corrected_20261128")
PHASES = ["Ag2S", "AgF", "Li2O", "Li2S", "Li3N", "Li3PO4", "LiF"]
# vasp stress position -> Voigt column index (line: xx yy zz xy yz zx)
POS_TO_VOIGT = [0, 1, 2, 5, 3, 4]
MAGS = [0.005, 0.01]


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


def elastic_K_G(C):
    """C: 6x6 Voigt (GPa) -> (K, G) Voigt-Reuss-Hill (GPa)."""
    S = np.linalg.inv(C)
    C3 = C[:3, :3]
    S3 = S[:3, :3]
    Bv = (C3[0, 0] + C3[1, 1] + C3[2, 2] + 2 * (C3[0, 1] + C3[0, 2] + C3[1, 2])) / 9.0
    Br = 1.0 / (S3[0, 0] + S3[1, 1] + S3[2, 2] + 2 * (S3[0, 1] + S3[0, 2] + S3[1, 2]))
    Gv = ((C3[0, 0] + C3[1, 1] + C3[2, 2])
          - (C3[0, 1] + C3[0, 2] + C3[1, 2])) / 15.0 \
        + (C[3, 3] + C[4, 4] + C[5, 5]) / 5.0
    Gr = 15.0 / (4 * (S3[0, 0] + S3[1, 1] + S3[2, 2])
                 - 4 * (S3[0, 1] + S3[0, 2] + S3[1, 2])
                 + 3 * (S[3, 3] + S[4, 4] + S[5, 5]))
    return 0.5 * (Bv + Br), 0.5 * (Gv + Gr)


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    full = {}
    for phase in PHASES:
        base = os.path.join(DEP, "%s_DFT_elastic_pilot_P40_v1_20261106" % phase)
        if not os.path.isdir(base):
            full[phase] = {"error": "missing pilot dir"}
            continue
        by_mag = {}
        strain_dirs = sorted(d for d in Path(base).iterdir()
                             if d.is_dir() and d.name.startswith("strain_"))
        for d in strain_dirs:
            p = d.name.split("_")
            mag, comp, sign = float(p[1]), int(p[2]), int(p[3])
            outcar = d / "OUTCAR"
            stress = last_stress(str(outcar))
            by_mag.setdefault(mag, {}).setdefault(comp, {})[sign] = {
                "case": d.name, "stress_GPa": stress,
                "OUTCAR_sha256": sha256_file(str(outcar))}
        phase_rows = []
        for mag in sorted(by_mag):
            comps = by_mag[mag]
            raw = np.zeros((6, 6))
            for comp in sorted(comps):
                plus = comps[comp][1]
                minus = comps[comp][-1]
                for j in range(6):
                    raw[comp, j] = (plus["stress_GPa"][j] - minus["stress_GPa"][j]) / (2.0 * mag)
            asym_raw = float(np.max(np.abs(raw - raw.T)))
            Cv = np.zeros((6, 6))
            for j in range(6):
                Cv[:, POS_TO_VOIGT[j]] = raw[:, j]
            asym_voigt = float(np.max(np.abs(Cv - Cv.T)))
            Csym = 0.5 * (Cv + Cv.T)
            K, G = elastic_K_G(Csym)
            K = float(K); G = float(G)
            phase_rows.append({
                "phase": phase, "magnitude": mag, "C_Voigt_GPa": Csym.tolist(),
                "max_asym_raw_GPa": round(asym_raw, 4),
                "max_asym_after_voigt_map_GPa": round(asym_voigt, 4),
                "K_VRH_GPa": round(K, 3), "G_VRH_GPa": round(G, 3),
                "n_outcars": 12,
                "outcar_sha256": sorted({c["OUTCAR_sha256"] for comp in comps.values() for c in comp.values()}),
            })
        full[phase] = phase_rows
        if len(phase_rows) == 2:
            dC = np.max(np.abs(np.array(phase_rows[0]["C_Voigt_GPa"]) - np.array(phase_rows[1]["C_Voigt_GPa"])))
        else:
            dC = None
        for pr in phase_rows:
            pr["dC_max_011_vs_005_GPa"] = (round(float(dC), 4) if dC is not None else None)
            rows.append(pr)

    csvp = os.path.join(OUT, "elastic_corrected_summary_20261128.csv")
    with open(csvp, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["phase", "magnitude", "C11", "C22", "C33", "C44", "C55", "C66",
                    "C12", "C13", "C23", "max_asym_raw_GPa", "max_asym_after_voigt_map_GPa",
                    "dC_max_011_vs_005_GPa", "K_VRH_GPa", "G_VRH_GPa"])
        for r in rows:
            C = np.array(r["C_Voigt_GPa"])
            w.writerow([r["phase"], r["magnitude"]] + [round(float(C[i, i]), 3) for i in range(6)]
                       + [round(float(C[0, 1]), 3), round(float(C[0, 2]), 3), round(float(C[1, 2]), 3),
                          r["max_asym_raw_GPa"], r["max_asym_after_voigt_map_GPa"],
                          r["dC_max_011_vs_005_GPa"], r["K_VRH_GPa"], r["G_VRH_GPa"]])

    jp = os.path.join(OUT, "elastic_corrected_20261128.json")
    json.dump({"scope": "re-analysis of archived 2026-11-06 frozen-ion pilots (raw OUTCARs); "
                         "not k-mesh/SCF-converged production elastic constants",
               "phases": full, "pos_to_voigt_note": "VASP line xx yy zz xy yz zx -> Voigt 0 1 2 5 3 4"},
              open(jp, "w"), indent=1)

    md = ["# Phase-1 elastic corrected re-analysis (2026-11-28, P40 CPU/Slurm)", "",
          "Source: frozen-ion DFT elastic pilots of 2026-11-06 (raw OUTCARs, archived, sha256 recorded).",
          "Fix: original parser placed shear entries at wrong positions (strain order vs VASP stress line "
          "order); columns remapped to Voigt order and symmetrized. Scope: re-analysis only - k-point/SCF "
          "convergence audit still required before production admission. No new DFT computed.", ""]
    md.append("| phase | mag | C11 | C22 | C33 | C44 | C55 | C66 | asym_raw | asym_voigt | dC(011-005) | K | G |")
    md.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        C = np.array(r["C_Voigt_GPa"])
        md.append("| %s | %.3f | %.1f | %.1f | %.1f | %.1f | %.1f | %.1f | %.3f | %.3f | %s | %.1f | %.1f |" % (
            r["phase"], r["magnitude"], C[0, 0], C[1, 1], C[2, 2], C[3, 3], C[4, 4], C[5, 5],
            r["max_asym_raw_GPa"], r["max_asym_after_voigt_map_GPa"],
            r["dC_max_011_vs_005_GPa"], r["K_VRH_GPa"], r["G_VRH_GPa"]))
    md += ["", "Reading: `asym_voigt` ~ 0 means the corrected matrix is self-consistent; "
               "`dC(011-005)` estimates strain-linearity noise; diagonal Cij vs k-mesh/SCF audit pending.", ""]
    open(os.path.join(OUT, "elastic_corrected_report_20261128.md"), "w").write("\n".join(md))
    print("=== ELASTIC CORRECTED REPARSE ===")
    for r in rows:
        print("%s mag=%s asym_raw=%.3f asym_voigt=%.3f K=%.1f G=%.1f dC=%s"
              % (r["phase"], r["magnitude"], r["max_asym_raw_GPa"], r["max_asym_after_voigt_map_GPa"],
                 r["K_VRH_GPa"], r["G_VRH_GPa"], r["dC_max_011_vs_005_GPa"]))


if __name__ == "__main__":
    main()