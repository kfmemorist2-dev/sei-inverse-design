#!/usr/bin/env python3
"""Stage-2 for Li/Ag bulk elastic reference: generate strain-audit VASP inputs
from the relaxed CONTCAR. Modes (cubic): comps 0-2 uniaxial, 3-5 shear,
6 = biaxial(xx,yy), 7 = hydrostatic, plus delta=0 reference. Frozen-ion statics
(NSW=0), metallic smearing, EDIFF=1e-8, ENCUT=700 (phase-audit parity).
"""
import argparse, hashlib, json, shutil
from pathlib import Path
import numpy as np
from ase.io import read, write

INCAR_AUDIT = """ADDGRID = True
ALGO = Normal
EDIFF = 1.0e-08
ENCUT = 700.0
GGA = Pe
IBRION = -1
ISIF = 2
ISMEAR = 1
SIGMA = 0.2
ISPIN = 1
ISYM = 2
KPAR = 1
LASPH = True
LCHARG = False
LORBIT = 11
LREAL = False
LWAVE = False
NCORE = 1
NELM = 200
NPAR = 1
NSW = 0
PREC = Accurate
"""

# components as (label, [(i,j,val)...]) with val in units of delta
COMPONENTS = [
    ("0", [(0, 0, 1.0)]),
    ("1", [(1, 1, 1.0)]),
    ("2", [(2, 2, 1.0)]),
    ("3", [(1, 2, 0.5), (2, 1, 0.5)]),
    ("4", [(0, 2, 0.5), (2, 0, 0.5)]),
    ("5", [(0, 1, 0.5), (1, 0, 0.5)]),
    ("6", [(0, 0, 1.0), (1, 1, 1.0)]),
    ("7", [(0, 0, 1.0), (1, 1, 1.0), (2, 2, 1.0)]),
]


def deform(ref, comp, sign, mag):
    atoms = ref.copy()
    eps = np.zeros((3, 3))
    for (i, j, v) in comp:
        eps[i, j] = sign * mag * v
    values, vectors = np.linalg.eigh(np.eye(3) + 2 * eps)
    deformation = (vectors * np.sqrt(values)) @ vectors.T
    atoms.set_cell(ref.cell @ deformation.T, scale_atoms=True)
    return atoms


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metal", required=True, help="Li or Ag")
    ap.add_argument("--root", default="<P40_SERVER_ROOT>/sei_inverse_design/deployment/metal_bulk_elastic_ref_v1_20261128")
    ap.add_argument("--meshes", nargs="+", type=int, default=[15, 19])
    ap.add_argument("--magnitude", type=float, default=0.01)
    args = ap.parse_args()
    d = Path(args.root) / args.metal
    con = d / "CONTCAR"
    pot = d / "POTCAR"
    if not con.exists():
        raise SystemExit("CONTCAR missing (run relax first): %s" % con)
    ref = read(str(con), format="vasp")
    meta = {"metal": args.metal, "magnitude": args.magnitude,
            "source_CONTCAR_sha256": hashlib.sha256(con.read_bytes()).hexdigest(),
            "potcar_sha256": hashlib.sha256(pot.read_bytes()).hexdigest(),
            "n_atoms": len(ref), "V0_A3": float(np.linalg.det(ref.cell)),
            "meshes": {}}
    for km in args.meshes:
        pd = d / "audit" / ("mesh_%dx%dx%d" % (km, km, km))
        zero = pd / "strain_0.000_0_0"
        zero.mkdir(parents=True, exist_ok=True)
        write(str(zero / "POSCAR"), ref, format="vasp", direct=True, vasp5=True, sort=True)
        shutil.copyfile(str(pot), str(zero / "POTCAR"))
        (zero / "INCAR").write_text(INCAR_AUDIT)
        (zero / "KPOINTS").write_text(
            "Automatic kpoint scheme\n0\nGamma\n%d %d %d\n0 0 0\n" % (km, km, km))
        if "zero_sha256" not in meta:
            meta["zero_sha256"] = hashlib.sha256((zero / "POSCAR").read_bytes()).hexdigest()
        cases = {}
        for label, comp in COMPONENTS:
            for sign in (-1, 1):
                name = "strain_%.3f_%s_%+d" % (args.magnitude, label, sign)
                cdir = pd / name
                cdir.mkdir(parents=True, exist_ok=True)
                atoms = deform(ref, comp, sign, args.magnitude)
                write(str(cdir / "POSCAR"), atoms, format="vasp", direct=True, vasp5=True, sort=True)
                shutil.copyfile(str(pot), str(cdir / "POTCAR"))
                (cdir / "INCAR").write_text(INCAR_AUDIT)
                (cdir / "KPOINTS").write_text(
                    "Automatic kpoint scheme\n0\nGamma\n%d %d %d\n0 0 0\n" % (km, km, km))
                cases[name] = {"component": label, "sign": sign,
                               "POSCAR_sha256": hashlib.sha256((cdir / "POSCAR").read_bytes()).hexdigest()}
        meta["meshes"]["%dx%dx%d" % (km, km, km)] = {"kmesh": [km, km, km], "n_cases": len(cases), "cases": cases}
    (d / "audit" / "audit_manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
    total = sum(1 + v["n_cases"] for v in meta["meshes"].values())
    print(json.dumps({"metal": args.metal, "V0_A3": meta["V0_A3"], "cases_per_mesh": 16, "total_audit_runs": total}))


if __name__ == "__main__":
    main()
