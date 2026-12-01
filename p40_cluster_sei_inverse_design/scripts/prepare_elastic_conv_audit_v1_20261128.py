#!/usr/bin/env python3
"""Generate elastic-convergence audit inputs: 6 phases x 2 dense k-meshes x 12 strain cases.

Reuses the frozen-ion strain recipe of prepare_phase_DFT_elastic_pilot_v1.py but with
configurable Gamma k-meshes and tighter SCF (EDIFF=1e-8) for production elastic
validation (M2). No VASP run here; the runner sbatch executes and parses.
"""
import argparse, hashlib, json, shutil
from pathlib import Path
import numpy as np
from ase.io import read, write

PHASES = ["Ag2S", "AgF", "Li2O", "Li2S", "Li3N", "Li3PO4"]
BULK_BASE = "<P40_SERVER_ROOT>/sei_inverse_design/deployment/phase_bulk_DFT_P40_v1_20261106"

INCAR_TEMPLATE = """ADDGRID = True
ALGO = Normal
EDIFF = 1.0e-08
ENCUT = 700.0
GGA = Pe
IBRION = -1
ISIF = 2
ISMEAR = 0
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
SIGMA = 0.05
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--phases", nargs="+", default=PHASES)
    ap.add_argument("--meshes", nargs="+", type=int, default=[7, 9])
    ap.add_argument("--magnitude", type=float, default=0.01)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    summary = {}
    for phase in args.phases:
        src = Path(BULK_BASE) / phase / "CONTCAR"
        pot = Path(BULK_BASE) / phase / "POTCAR"
        if not src.exists() or not pot.exists():
            summary[phase] = {"error": "missing bulk source"}
            continue
        ref = read(str(src), format="vasp")
        meta = {"phase": phase, "source": str(src),
                "source_sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
                "potcar_sha256": hashlib.sha256(pot.read_bytes()).hexdigest(),
                "meshes": {}, "magnitude": args.magnitude}
        for km in args.meshes:
            pd = out / phase / ("mesh_%dx%dx%d" % (km, km, km))
            pd.mkdir(parents=True, exist_ok=True)
            cases = {}
            for component in range(6):
                for sign in [-1, 1]:
                    name = "strain_%.3f_%d_%+d" % (args.magnitude, component, sign)
                    d = pd / name
                    d.mkdir(exist_ok=True)
                    atoms = ref.copy()
                    eps = np.zeros((3, 3))
                    if component < 3:
                        eps[component, component] = sign * args.magnitude
                    else:
                        a, b = [(1, 2), (0, 2), (0, 1)][component - 3]
                        eps[a, b] = eps[b, a] = sign * args.magnitude / 2
                    values, vectors = np.linalg.eigh(np.eye(3) + 2 * eps)
                    deformation = (vectors * np.sqrt(values)) @ vectors.T
                    atoms.set_cell(ref.cell @ deformation.T, scale_atoms=True)
                    write(str(d / "POSCAR"), atoms, format="vasp", direct=True, vasp5=True, sort=True)
                    shutil.copyfile(str(pot), str(d / "POTCAR"))
                    (d / "INCAR").write_text(INCAR_TEMPLATE)
                    (d / "KPOINTS").write_text(
                        "Automatic kpoint scheme\n0\nGamma\n%d %d %d\n0 0 0\n" % (km, km, km))
                    cases[name] = {
                        "magnitude": args.magnitude, "component": component, "sign": sign,
                        "deformation_gradient": deformation.tolist(),
                        "POSCAR_sha256": hashlib.sha256((d / "POSCAR").read_bytes()).hexdigest()}
            meta["meshes"]["%dx%dx%d" % (km, km, km)] = {"kmesh": [km, km, km], "cases": cases}
        (out / phase / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
        summary[phase] = {"meshes": args.meshes, "cases_per_mesh": 12,
                          "source_sha256": meta["source_sha256"]}
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()