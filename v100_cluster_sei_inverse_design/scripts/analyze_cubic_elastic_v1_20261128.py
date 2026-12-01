#!/usr/bin/env python3
"""Fit cubic elastic constants (C11, C12, C44) for Li/Ag bulk reference from
frozen-ion strain statics (audit dirs produced by
generate_metal_audit_from_conctar_v1_20261128.py).

Modes (Voigt, delta=0.01):
  0/1/2 uniaxial           : dE/V = 0.5 C11 d^2
  3/4/5 shear              : dE/V = 0.5 C44 d^2
  6  biaxial (xx,yy)       : dE/V = (C11 + C12) d^2
  7  hydrostatic           : dE/V = 4.5 K d^2
Uses E(delta) + E(-delta) - 2 E0 from the delta=0 reference run.
VRH: G_V=(C11-C12+3C44)/5, 5/G_R=4/(C11-C12)+3/C44, K=(C11+2C12)/3.
"""
import argparse, json, re, sys
from pathlib import Path
import numpy as np
from ase.io import read

ENERGY_RE = re.compile(r"free  energy\s+TOTEN\s*=\s*([-\d.]+)")


def tot_energy(outcar):
    val = None
    for line in Path(outcar).read_text(errors="ignore").splitlines():
        m = ENERGY_RE.search(line)
        if m:
            val = float(m.group(1))
    return val


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metal", required=True)
    ap.add_argument("--root", default="<P40_SERVER_ROOT>/sei_inverse_design/deployment/metal_bulk_elastic_ref_v1_20261128")
    ap.add_argument("--out", default="<P40_SERVER_ROOT>/sei_inverse_design/results/metal_bulk_elastic_ref_20261128")
    args = ap.parse_args()
    d = Path(args.root) / args.metal
    audit = d / "audit"
    V0 = float(np.linalg.det(read(str(d / "CONTCAR"), format="vasp").cell))
    delta = 0.01
    rows = []
    for mesh in sorted(p.name for p in audit.iterdir() if p.name.startswith("mesh_")):
        E0 = tot_energy(audit / mesh / "strain_0.000_0_0" / "OUTCAR")
        if E0 is None:
            raise SystemExit("delta=0 OUTCAR missing for %s" % mesh)
        e_ua, e_sh, e_bi, e_hyd = [], [], [], []
        for name, comp, key in [("0", 0, e_ua), ("1", 0, e_ua), ("2", 0, e_ua),
                                ("3", 1, e_sh), ("4", 1, e_sh), ("5", 1, e_sh),
                                ("6", 2, e_bi), ("7", 3, e_hyd)]:
            ep = tot_energy(audit / mesh / ("strain_0.010_%s_+1" % name) / "OUTCAR")
            em = tot_energy(audit / mesh / ("strain_0.010_%s_-1" % name) / "OUTCAR")
            if ep is None or em is None:
                raise SystemExit("missing OUTCAR for %s/%s" % (mesh, name))
            a = (ep + em - 2.0 * E0) / (2.0 * delta ** 2)   # dE = a d^2
            key.append(a / V0)                              # units: eV/A3 -> GPa (162.6)
        voron = lambda x: float(np.mean(x))
        C11 = voron(e_ua) * 2.0
        C44 = voron(e_sh) * 2.0
        C12_bi = voron(e_bi) - C11
        K_hyd = voron(e_hyd) / 4.5
        C12_hyd = (3.0 * K_hyd - C11) / 2.0
        C12 = 0.5 * (C12_bi + C12_hyd)
        K = (C11 + 2.0 * C12) / 3.0
        Gv = (C11 - C12 + 3.0 * C44) / 5.0
        Gr = 5.0 * C44 * (C11 - C12) / (4.0 * C44 + 3.0 * (C11 - C12))
        gpa = 160.21766208
        rows.append({"metal": args.metal, "mesh": mesh, "E0_eV": E0,
                     "C11_GPa": C11 * gpa, "C12_bia_GPa": C12_bi * gpa,
                     "C12_hyd_GPa": C12_hyd * gpa, "C12_GPa": C12 * gpa,
                     "C44_GPa": C44 * gpa, "K_hydro_GPa": K_hyd * gpa,
                     "K_voigt_GPa": K * gpa, "Gv_GPa": Gv * gpa, "Gr_GPa": Gr * gpa,
                     "Gvrh_GPa": 0.5 * (Gv + Gr) * gpa})
    print(json.dumps(rows, indent=2))
    if args.out:
        outd = Path(args.out)
        outd.mkdir(parents=True, exist_ok=True)
        (outd / ("metal_%s_elastic_20261128.json" % args.metal)).write_text(json.dumps(rows, indent=2) + "\n")
        with open(outd / ("metal_%s_elastic_20261128.csv" % args.metal), "w") as f:
            cols = list(rows[0].keys())
            f.write(",".join(cols) + "\n")
            for r in rows:
                f.write(",".join(str(r[c]) for c in cols) + "\n")


if __name__ == "__main__":
    main()
