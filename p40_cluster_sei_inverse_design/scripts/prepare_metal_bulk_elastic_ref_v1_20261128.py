#!/usr/bin/env python3
"""Prepare Li & Ag bulk elastic reference inputs (stage-1 relax).

FCC conventional cells seeded from experimental lattice constants (room-temp
values, used ONLY as starting geometry; all reported properties come from our
own VASP runs, never literature). Metallic smearing (ISMEAR=1, SIGMA=0.2).
Stage-2 (strain audit at relaxed CONTCAR) is generated inside the GPU sbatch
by generate_metal_audit_from_conctar_v1_20261128.py.
"""
import argparse, hashlib, json, shutil
from datetime import datetime, timezone
from pathlib import Path
from ase.io import read, write

ROOT = Path("<P40_SERVER_ROOT>/sei_inverse_design")
OUT = ROOT / "deployment/metal_bulk_elastic_ref_v1_20261128"
PAWLIB = ROOT / "runtime/private_PAW_supplement_v1/potpaw_PBE"

METALS = {
    "Li": {"a0_Ang": 3.5092, "potcar": PAWLIB / "Li_sv/POTCAR", "note": "FCC a0(exp) reference only"},
    "Ag": {"a0_Ang": 4.0853, "potcar": PAWLIB / "Ag/POTCAR", "note": "FCC a0(exp) reference only"},
}

INCAR_RELAX = """ADDGRID = True
ALGO = Normal
EDIFF = 1.0e-06
EDIFFG = -0.01
ENCUT = 700.0
GGA = Pe
IBRION = 2
ISIF = 3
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
NSW = 200
PREC = Accurate
"""


def fcc_conventional(a):
    from ase import Atoms
    cell = a * 1.0
    sp = "X"
    atoms = Atoms(symbols=[sp] * 4, cell=[cell] * 3, pbc=True, scaled_positions=[
        (0, 0, 0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)])
    return atoms


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kmesh", type=int, default=15)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = {"round": "2026-11-28 P40 CPU prep (goal continuation)",
                "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "protocol": "EN CUT=700 GGA=Pe ISMEAR=1 SIGMA=0.2 ISIF=3 IBRION=2 NSW=200 "
                            "EDIFF=1e-6 EDIFFG=-0.01 PREC=Accurate LREAL=F ISYM=2",
                "kmesh_relax": [args.kmesh] * 3,
                "seeding": "FCC conventional cells from experimental lattice constants "
                           "(starting geometry only); all final values from own VASP runs.",
                "metals": {}}
    for name, M in METALS.items():
        d = OUT / name
        d.mkdir(parents=True, exist_ok=True)
        atoms = fcc_conventional(M["a0_Ang"])
        atoms.set_chemical_symbols([name] * len(atoms))  # real element now
        atoms.set_initial_charges([0.0] * len(atoms))
        write(str(d / "POSCAR"), atoms, format="vasp", direct=True, vasp5=True, sort=True)
        shutil.copyfile(str(M["potcar"]), str(d / "POTCAR"))
        (d / "INCAR_relax").write_text(INCAR_RELAX)
        (d / "KPOINTS_relax").write_text("Automatic kpoint scheme\n0\nGamma\n%d %d %d\n0 0 0\n"
                                          % (args.kmesh, args.kmesh, args.kmesh))
        manifest["metals"][name] = {
            "a0_seed_Ang": M["a0_Ang"], "n_atoms": len(atoms),
            "element": [a for a in set(atoms.get_chemical_symbols())],
            "POSCAR_sha256": hashlib.sha256((d / "POSCAR").read_bytes()).hexdigest(),
            "POTCAR_sha256": hashlib.sha256((d / "POTCAR").read_bytes()).hexdigest(),
            "POTCAR_species": _potcar_species(str(d / "POTCAR")),
            "INCAR_relax_sha256": hashlib.sha256((d / "INCAR_relax").read_bytes()).hexdigest(),
            "KPOINTS_relax_sha256": hashlib.sha256((d / "KPOINTS_relax").read_bytes()).hexdigest(),
            "note": M["note"]}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({k: v for k, v in manifest["metals"].items()}, indent=2))


import re as _re

VRH = _re.compile(r"VRHFIN\s*=\s*([A-Za-z0-9_]+)")


def _potcar_species(path):
    m = VRH.findall(Path(path).read_text(errors="ignore"))
    return [x for x in m] if m else []


if __name__ == "__main__":
    main()
