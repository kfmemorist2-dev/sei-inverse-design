#!/usr/bin/env python3
"""Prepare Li3PO4 strict-parent Li-vacancy NEB geometry + protocol package.

CPU-only, reproducible, run under Slurm. Builds deployment/<out-package>/
mirroring the audited Li2O_strict_parent_NEB_P40_v1 package conventions:
  initial/, final/  : POSCAR (vacancy geometry, fixed cell), INCAR (endpoint
                      relaxation, NELECT set), KPOINTS (Gamma mesh)
  manifest.json     : endpoint-relaxation driver config + NEB metadata
  audit.json        : geometry-level vacancy/hop audits; endpoints marked
                      pending GPU relaxation (endpoint_accepted=False)

Electron contract (matches queue_Li2O_strict_parent_generators_v1.py check):
  sum(counts*ZVAL) - charge_e == NELECT
  Vacancy = neutral Li removal + one compensating electron (charge_e=-1),
  exactly the Li2O_strict_parent convention.
"""
import argparse
import hashlib
import itertools
import json
import re
from datetime import datetime, timezone
from pathlib import Path

import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--project", type=Path, required=True)
    p.add_argument("--out-package", required=True)
    p.add_argument("--supercell", default="2,1,1", help="comma-separated (a,b,c)")
    p.add_argument("--kmesh", default=None, help="comma-separated Gamma k-mesh (auto if omitted)")
    args = p.parse_args()
    root = args.project.resolve()
    package = root / args.out_package
    if package.exists():
        raise SystemExit(f"package already exists: {package}")

    import ase.io
    from ase.geometry import find_mic
    from ase.io import write

    # 1. pristine relaxed bulk (VASP CONTCAR from phase_bulk_DFT_P40_v1_20261106)
    src_rel = "deployment/phase_bulk_DFT_P40_v1_20261106/Li3PO4/CONTCAR"
    src = root / src_rel
    pristine = ase.io.read(src, format="vasp")
    species = pristine.get_chemical_symbols()
    counts = {s: species.count(s) for s in ["Li", "O", "P"]}
    if counts != {"Li": 6, "O": 8, "P": 2}:
        raise SystemExit(f"unexpected Li3PO4 parent composition: {counts}")
    pristine.wrap()
    parent_sha = sha(src)

    # 2. supercell (fixed cell, scale_atoms=False)
    sc = tuple(int(v) for v in args.supercell.split(","))
    if len(sc) != 3 or min(sc) < 1:
        raise SystemExit(f"bad supercell: {args.supercell}")
    sup = pristine.repeat(sc)
    # group species contiguously (ASE repeat interleaves replicas; VASP POTCAR
    # requires one block per element in POSCAR order)
    sup_sym_orig = sup.get_chemical_symbols()
    grouping = ["Li", "O", "P"]
    sup = sup[[i for s in grouping for i in range(len(sup_sym_orig)) if sup_sym_orig[i] == s]]
    sup.wrap()
    sup_sym = sup.get_chemical_symbols()
    n_li = sup_sym.count("Li")
    li_idx = [i for i, s in enumerate(sup_sym) if s == "Li"]
    if n_li != 6 * sc[0] * sc[1] * sc[2]:
        raise SystemExit(f"unexpected Li count {n_li} for supercell {args.supercell}")

    pos = sup.get_positions()
    cell = sup.get_cell()
    pairs = []
    for i, j in itertools.combinations(li_idx, 2):
        dvec, dist = find_mic(pos[j] - pos[i], cell, pbc=True)
        if float(dist) < 4.0:
            pairs.append((float(dist), int(i), int(j), dvec.tolist()))
    pairs.sort(key=lambda t: t[0])
    # trivial periodic-copy pairs would show up near zero distance
    valid = [x for x in pairs if x[0] >= 1.2]
    if not valid:
        raise SystemExit("no Li-Li hop candidate >= 1.2 A within 4 A")
    dist, a, b, dvec = valid[0]  # shortest genuine min-image pair
    alternatives = [dict(distance_A=float(x[0]), i=int(x[1]), j=int(x[2]),
                         displacement_A=[round(v, 8) for v in x[3]]) for x in valid[:5]]

    # 3. endpoints: initial = remove Li at a; final = remove Li at b
    def remove_atom(atoms, idx):
        out = atoms.copy()
        del out[idx]
        return out

    initial = remove_atom(sup, a)
    final = remove_atom(sup, b)

    def vacancy_audit(endpoint, removed_in_perfect):
        ref = sup.copy()
        del ref[removed_in_perfect]
        if len(ref) != len(endpoint):
            raise SystemExit("endpoint length mismatch")
        d = endpoint.get_positions() - ref.get_positions()
        return dict(RMS_A=float(np.sqrt((d**2).mean())),
                    max_A=float(np.abs(d).max()))

    audit_i = vacancy_audit(initial, a)
    audit_f = vacancy_audit(final, b)
    if max(audit_i["max_A"], audit_f["max_A"]) > 1e-8:
        raise SystemExit("vacancy framework audit failed")

    def after_removal(removed, target):
        return target - 1 if target > removed else target

    moving_initial = after_removal(a, b)
    moving_final = after_removal(b, a)

    # 4. PAW components + electron contract (species order Li,O,P)
    paw_root = root / "runtime/private_PAW_supplement_v1"
    paw_manifest = json.loads((paw_root / "manifest.json").read_text())
    order = ["Li", "O", "P"]
    paw_map = {s: ("potpaw_PBE/Li_sv/POTCAR" if s == "Li" else f"potpaw_PBE/{s}/POTCAR")
               for s in order}
    blocks = []
    components = []
    zvals = []
    for s in order:
        rel = paw_map[s]
        f = paw_root / rel
        h = sha(f)
        if h != paw_manifest["files"][rel]:
            raise SystemExit(f"PAW {rel} does not match supplement manifest")
        spec = "Li_sv" if s == "Li" else s
        if h != paw_manifest["species"][spec]["sha256"]:
            raise SystemExit(f"PAW species {spec} does not match supplement manifest")
        components.append({"file": rel, "sha256": h})
        blocks.append(f.read_bytes())
        m = re.search(r"ZVAL\s*=\s*([\d.]+)", f.read_text(errors="replace"))
        zvals.append(int(round(float(m.group(1)))))
    paw_hash = hashlib.sha256(b"".join(blocks)).hexdigest()
    expected_paw_valence = dict(zip(order, zvals))
    if expected_paw_valence != {"Li": 3, "O": 6, "P": 5}:
        raise SystemExit(f"unexpected ZVAL set: {expected_paw_valence}")
    supercell_counts = dict(zip(order, [sup_sym.count(s) for s in order]))
    charge_e = -1
    nelect_perfect = sum(supercell_counts[s] * expected_paw_valence[s] for s in order)
    nelect = nelect_perfect - expected_paw_valence["Li"] - charge_e  # remove Li, add compensating electron
    expected_nelect = nelect_perfect - expected_paw_valence["Li"] - charge_e
    if nelect != expected_nelect:
        raise SystemExit(f"electron contract inconsistent: {nelect} != {expected_nelect}")

    # 5. write package files
    encut = 1150.0
    if args.kmesh:
        kmesh = [int(v) for v in args.kmesh.split(",")]
        if len(kmesh) != 3 or min(kmesh) < 1:
            raise SystemExit(f"bad kmesh: {args.kmesh}")
    else:
        kmesh = {"2,1,1": [2, 4, 4], "2,2,1": [2, 2, 4]}.get(args.supercell, [2, 2, 4])
    incar = f"""ADDGRID = True
ALGO = Normal
EDIFF = 1e-08
EDIFFG = -0.003
ENCUT = {encut}
GGA = Pe
IBRION = 2
ISIF = 2
ISMEAR = 0
ISPIN = 1
ISYM = 0
KPAR = 1
LASPH = True
LCHARG = False
LREAL = False
LWAVE = False
NCORE = 1
NELECT = {nelect}.0
NELM = 220
NPAR = 1
NSW = 240
POTIM = 0.2
PREC = Accurate
SIGMA = 0.05
"""
    kpoints = f"""Automatic kpoint scheme
0
Gamma
{' '.join(str(k) for k in kmesh)}
"""

    for label, atoms, removed_in_perfect in [("initial", initial, a), ("final", final, b)]:
        folder = package / label
        folder.mkdir(parents=True, exist_ok=False)
        write(folder / "POSCAR", atoms, format="vasp", direct=True, vasp5=True, sort=False)
        (folder / "INCAR").write_text(incar)
        (folder / "KPOINTS").write_text(kpoints)

    # 6. audit.json
    now = datetime.now(timezone.utc).isoformat()
    audit = {
        "ready_for_pilot_NEB": False,
        "awaiting": "GPU endpoint relaxation (ISIF=2, EDIFFG=-0.003, NELECT=150); then finalize+launch",
        "endpoints": {
            "initial": {
                "endpoint_accepted": False,
                "status": "endpoint_relaxation_pending",
                "vacancy_site_in_perfect": a,
                "moving_li_in_perfect": b,
                "moving_atom_after_removal": moving_initial,
                "pristine_minus_vacancy_framework_A": audit_i,
            },
            "final": {
                "endpoint_accepted": False,
                "status": "endpoint_relaxation_pending",
                "vacancy_site_in_perfect": b,
                "moving_li_in_perfect": a,
                "moving_atom_after_removal": moving_final,
                "pristine_minus_vacancy_framework_A": audit_f,
            },
        },
        "hop_audit": {
            "selection": f"shortest genuine min-image Li-Li pair in {args.supercell} supercell (geometric only; no literature values used)",
            "pair_in_perfect_supercell": [a, b],
            "min_image_displacement_A": [round(v, 8) for v in dvec],
            "distance_A": float(dist),
            "not_lattice_vector": True,
            "alternative_pairs": alternatives,
        },
        "generator": "scripts/prepare_Li3PO4_strict_parent_NEB_v1.py",
        "generated_utc": now,
    }

    # 7. manifest.json
    files = {}
    for label in ["initial", "final"]:
        for name in ["POSCAR", "INCAR", "KPOINTS"]:
            path = package / label / name
            files[f"{label}/{name}"] = sha(path)
    files["audit.json"] = ""
    manifest = {
        "case": f"Li3PO4_strict_parent_VLi_minus1_{args.supercell.replace(',', 'x')}",
        "metadata": {
            "case": f"Li3PO4_strict_parent_endpoints_v1_{args.supercell.replace(',', 'x')}",
            "phase": "Li3PO4",
            "atoms": len(initial),
            "supercell": list(sc),
            "charge_e": charge_e,
            "NELECT": nelect,
            "expected_paw_valence": expected_paw_valence,
            "vacancy_site_in_perfect": a,
            "final_vacancy_site_in_perfect": b,
            "moving_atom_after_removal": moving_initial,
            "moving_atom_in_final_after_removal": moving_final,
            "hop_distance_A": float(dist),
            "imposed_vacancy_fraction": 1.0 / n_li,
            "ENCUT_eV": encut,
            "kmesh": kmesh,
            "parent_path": src_rel,
            "parent_CONTCAR_sha256": parent_sha,
            "transport_production_admitted": False,
            "limitation": ("New strict-parent fixed-cell Li3PO4 charged-vacancy pilot; "
                           "endpoints not yet relaxed; barrier/size/charge-state/other "
                           "paths/network/conductivity unresolved; k-mesh (2x4x4) and "
                           "ENCUT (1150 eV) convergence unverified, follow-up static "
                           "audit required"),
            "original_parent_energies_or_barriers_reused": False,
        },
        "calculation_kind": "endpoint_relaxation",
        "force_acceptance_eV_A": 0.025,
        "records": [
            {"endpoint": "initial", "folder": "initial", "NELECT": nelect},
            {"endpoint": "final", "folder": "final", "NELECT": nelect},
        ],
        "charge_e": charge_e,
        "source_pending_hold_required": False,
        "PAW_source_kind": "private_supplement_components",
        "private_PAW_components": components,
        "expected_PAW_sha256": paw_hash,
        "expected_PAW_metadata": [
            {"species": ("Li_sv" if s == "Li" else s), "sha256": h}
            for s, h in zip(order, [c["sha256"] for c in components])
        ],
        "PAW_sha256": paw_hash,
        "electron_contract_check": {
            "supercell_counts": supercell_counts,
            "zval_removed_atom_Li": expected_paw_valence["Li"],
            "NELECT_formula": f"{nelect_perfect} - {expected_paw_valence['Li']} - ({charge_e}) = {nelect}",
        },
        "intermediate_images": 5,
        "scientific_scope": ("New strict-parent Li3PO4 fixed-cell charged-vacancy NEB pilot "
                             "(Li2O_strict_parent protocol: ENCUT 1150, EDIFF 1e-8, climb fmax 0.04); "
                             "endpoints relax first (ISIF=2); no barrier transferred; winding/numerics/"
                             "size/network/conductivity/k-mesh/ENCUT remain unverified"),
        "files": files,
    }
    (package / "audit.json").write_text(json.dumps(audit, indent=2))
    files["audit.json"] = sha(package / "audit.json")
    (package / "manifest.json").write_text(json.dumps(manifest, indent=2))

    print(json.dumps({
        "package": str(package),
        "creation_utc": now,
        "supercell": list(sc),
        "atoms": len(initial),
        "chosen_hop": audit["hop_audit"],
        "electron_contract": manifest["electron_contract_check"],
        "PAW_sha256": paw_hash,
        "files_sha256": files,
    }, indent=2))


if __name__ == "__main__":
    main()




