#!/usr/bin/env python3
"""SEI Phase-1 M4: metal-surface k/vacuum/thickness convergence-audit input prep (P40).

Stage intent: production-admit Li/Ag metal surface energies currently flagged
"complete_requires_k_vacuum_thickness_convergence_audit" (see
queue/metal_surface_energy_pilot_P40_v1_20261111/result.json and the Phase-1
evidence matrix contact_validation_status). Geometry/protocol replicate the pilot
slabs exactly (ASE surface() kernel, static INCAR ENCUT 700 / EDIFF 1e-6 / GGA Pe /
NSW 0 / ISMEAR 1 / SIGMA 0.2, fix bottom two layers, Gamma 5x5x1 pilot k-mesh).

Variants per case (Li_100/Li_110/Li_111, Ag_100/Ag_110/Ag_111):
  k7, k9     : pilot POSCAR byte-identical, KPOINTS 7x7x1 / 9x9x1  (k audit)
  vac12,vac20: ASE rebuild vacuum 12/20 A, 3 layers                     (vacuum audit)
  thick4     : ASE rebuild vacuum 15 A, 4 layers                        (thickness audit)

Output: <out>/{Li,Ag}/<case>_<variant>/{POSCAR,INCAR,KPOINTS,POTCAR} + manifest.json
(sha256 provenance; geometry delta vs pilot recorded). All computation stays behind
Slurm (metal_surface_conv_audit_P40_v1_20261128_GPU.sbatch runs the statics).
"""
import argparse, hashlib, json, shutil
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from ase.io import read, write
from ase.build import surface
from ase.constraints import FixAtoms

INCAR = """ADDGRID = True
ALGO = Normal
EDIFF = 1.0e-06
ENCUT = 700.0
GGA = Pe
IBRION = 2
ISIF = 2
ISMEAR = 1
ISPIN = 1
ISYM = 0
KPAR = 1
LASPH = True
LCHARG = False
LORBIT = 11
LREAL = False
LWAVE = False
NCORE = 1
NELM = 180
NPAR = 1
NSW = 0
PREC = Accurate
SIGMA = 0.20
"""

def sha256p(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def hkl_of(case: str):
    d = case.split("_")[1]
    return (int(d[0]), int(d[1]), int(d[2]))

def build_slab(bulk, hkl, layers, vacuum):
    slab = surface(bulk, hkl, layers=layers, vacuum=vacuum)
    zs = np.array([a.z for a in slab])
    levels = []
    for z in zs:
        if not levels or abs(z - levels[-1]) > 1e-4:
            levels.append(z)
    fixed = set(levels[:2])
    cons = FixAtoms(indices=[i for i, z in enumerate(zs) if any(abs(z - f) < 1e-4 for f in fixed)])
    slab.set_constraint(cons)
    return slab

def write_vasp(d: Path, slab, potcar: Path, kpts):
    d.mkdir(parents=True, exist_ok=True)
    write(d / "POSCAR", slab, format="vasp", direct=True, vasp5=True, sort=True)
    shutil.copyfile(potcar, d / "POTCAR")
    (d / "INCAR").write_text(INCAR)
    (d / "KPOINTS").write_text("Automatic kpoint scheme\n0\nGamma\n%d %d %d\n0 0 0\n" % kpts)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True)
    ap.add_argument("--out", required=True,
                    help="deployment/phase1_metal_surface_conv_audit_20261128")
    ap.add_argument("--layers-vac-variants", type=int, nargs="+", default=[12, 20])
    args = ap.parse_args()
    root = Path(args.project)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    metals = {
        "Li": {"bulk_rel": "reference_metal_DFT_P40_v1_20261106/Li_bcc",
               "pilot_rel": "Li_surface_reference_DFT_P40_v1_20261106",
               "cases": ["Li_100", "Li_110", "Li_111"]},
        "Ag": {"bulk_rel": "reference_metal_DFT_P40_v1_20261106/Ag_fcc",
               "pilot_rel": "Ag_surface_reference_DFT_P40_v1_20261110",
               "cases": ["Ag_100", "Ag_110", "Ag_111"]},
    }
    vac_vals = [float(v) for v in args.layers_vac_variants]
    meta = {
        "stage": "phase1_metal_surface_conv_audit_v1_20261128",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "protocol": {"ENCUT_eV": 700.0, "EDIFF": 1.0e-6, "GGA": "Pe", "NSW": 0,
                     "ISMEAR": 1, "SIGMA": 0.2, "kmesh_pilot": [5, 5, 1],
                     "vacuum_pilot_A": 15.0, "layers_pilot": 3,
                     "fix_bottom_levels": 2},
        "variants": {"k7": [7, 7, 1], "k9": [9, 9, 1],
                     "vac12": {"vacuum_A": 12.0, "layers": 3},
                     "vac20": {"vacuum_A": 20.0, "layers": 3},
                     "thick4": {"vacuum_A": 15.0, "layers": 4}},
        "cases": {},
    }
    for metal, spec in metals.items():
        bulk_dir = root / "deployment" / spec["bulk_rel"]
        pilot_dir = root / "deployment" / spec["pilot_rel"]
        bulk = read(str(bulk_dir / "CONTCAR"), format="vasp")
        potcar = bulk_dir / "POTCAR"
        for case in spec["cases"]:
            hkl = hkl_of(case)
            case_meta = {"hkl": list(hkl), "variants": {}}
            pilot_poscar = pilot_dir / case / "POSCAR"
            pilot_sha = sha256p(pilot_poscar) if pilot_poscar.exists() else None
            case_meta["pilot_poscar_sha256"] = pilot_sha
            # k variants: geometry byte-identical to the pilot statics
            for vname, kmesh in [("k7", [7, 7, 1]), ("k9", [9, 9, 1])]:
                d = out / metal / ("%s_%s" % (case, vname))
                d.mkdir(parents=True, exist_ok=True)

                shutil.copyfile(pilot_poscar, d / "POSCAR")
                shutil.copyfile(potcar, d / "POTCAR")
                (d / "INCAR").write_text(INCAR)
                (d / "KPOINTS").write_text("Automatic kpoint scheme\n0\nGamma\n%d %d %d\n0 0 0\n" % tuple(kmesh))
                case_meta["variants"][vname] = {
                    "kind": "kpoint", "kmesh": list(kmesh),
                    "POSCAR_sha256": sha256p(d / "POSCAR"),
                    "geometry_source": "pilot_POSCAR_copy",
                    "pilot_poscar_sha256_match": sha256p(d / "POSCAR") == pilot_sha,
                }
            # geometry variants (vacuum / thickness)
            for v in vac_vals:
                vname = "vac%d" % int(v)
                d = out / metal / ("%s_%s" % (case, vname))
                slab = build_slab(bulk, hkl, 3, v)
                write_vasp(d, slab, potcar, (5, 5, 1))
                case_meta["variants"][vname] = {
                    "kind": "vacuum", "vacuum_A": v, "layers": 3,
                    "natoms": len(slab), "POSCAR_sha256": sha256p(d / "POSCAR"),
                    "geometry_source": "ASE_surface_rebuild",
                    "PILOT_sha256": pilot_sha,
                }
            d = out / metal / ("%s_thick4" % case)
            slab = build_slab(bulk, hkl, 4, 15.0)
            write_vasp(d, slab, potcar, (5, 5, 1))
            case_meta["variants"]["thick4"] = {
                "kind": "thickness", "vacuum_A": 15.0, "layers": 4,
                "natoms": len(slab), "POSCAR_sha256": sha256p(d / "POSCAR"),
                "geometry_source": "ASE_surface_rebuild",
                "PILOT_sha256": pilot_sha,
            }
            meta["cases"][case] = case_meta
    (out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))

if __name__ == "__main__":
    main()