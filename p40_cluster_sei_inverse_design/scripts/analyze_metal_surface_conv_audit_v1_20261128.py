#!/usr/bin/env python3
"""SEI Phase-1 M4: metal-surface k/vacuum/thickness convergence-audit analyzer (CPU, post-GPU).

Consumes the static energies produced by metal_surface_conv_audit_P40_v1_20261128_GPU.sbatch
(+ the pilot statics) and admits production metal surface energies for Li/Ag low-index
surfaces. Fully self-contained on raw outputs: bulk E0 per atom and slab total energies
are re-derived from OUTCARs (ase vasp-out; TOTEN fallback), then cross-checked against
queue/reference_metal_DFT_P40_v1_20261106/result.json bulk values.

Admission (documented provisional tolerances, J/m2):
  k convergence   : max|d(gamma)| over 5x5->7x7->9x9  <= 0.02
  vacuum          : max|d(gamma)| over 12->15->20 A    <= 0.02
  thickness       : |d(gamma)| over 3->4 layers        <= 0.05
Production value = pilot gamma (original protocol geometry) once admitted.

Writes results/phase1_metal_surface_conv_audit_20261128.{json,csv,md}.
Dry-run safe: cases with missing OUTCARs get status pending_audit_data.
"""
import argparse, csv, json, re
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from ase.io import read

K_TOL = 0.02     # J/m2
VAC_TOL = 0.02
THICK_TOL = 0.05

def bulk_energy_from_outcar(outcar: Path):
    # Bulk reference convention (matches queue/reference_metal_DFT_P40_v1_20261106/result.json):
    # last "free  energy   TOTEN" line / natoms. Verified delta == 0 against result.json.
    val = None
    for line in open(outcar, errors="ignore"):
        m = re.search(r"free  energy   TOTEN\s*=\s*([-\d.E+]+)", line)
        if m:
            val = float(m.group(1))
    if val is None:
        raise ValueError("no TOTEN parsed from %s" % outcar)
    return val

def slab_energy_from_outcar(outcar: Path):
    # Slab reference convention (matches pilot Li/Ag_surface_reference result.json energy_eV):
    # ase vasp-out get_potential_energy() == final energy(sigma->0); TOTEN fallback.
    try:
        atoms = read(str(outcar), format="vasp-out")
        return float(atoms.get_potential_energy())
    except Exception:
        val = None
        for line in open(outcar, errors="ignore"):
            m = re.search(r"free  energy   TOTEN\s*=\s*([-\d.E+]+)", line)
            if m:
                val = float(m.group(1))
        if val is None:
            raise ValueError("no total energy parsed from %s" % outcar)
        return val

def area_A2(atoms):
    a = np.asarray(atoms.cell)[0]
    b = np.asarray(atoms.cell)[1]
    return float(np.linalg.norm(np.cross(a, b)))

def gamma_of(outcar: Path, n_atoms, bulk_e_per_atom, slab_energy_fn):
    e = slab_energy_fn(outcar)
    atoms = read(str(outcar.parent / "POSCAR"), format="vasp")
    area = area_A2(atoms)
    dE = e - n_atoms * bulk_e_per_atom
    return dE * 1.602176634e-19 / (2 * area * 1e-20), e, area, dE

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True)
    ap.add_argument("--out", required=True,
                    help="results/phase1_metal_surface_conv_audit_20261128 (base; .json/.csv/.md appended)")
    args = ap.parse_args()
    root = Path(args.project)
    outbase = Path(args.out)

    bulk_dir = root / "deployment" / "reference_metal_DFT_P40_v1_20261106"
    audit_dir = root / "deployment" / "phase1_metal_surface_conv_audit_20261128"
    pilot_dirs = {
        "Li": root / "deployment" / "Li_surface_reference_DFT_P40_v1_20261106",
        "Ag": root / "deployment" / "Ag_surface_reference_DFT_P40_v1_20261110",
    }

    bulk_ref = json.loads((root / "queue" / "reference_metal_DFT_P40_v1_20261106" / "result.json").read_text())
    bulk_by_phase = {r["phase"]: float(r["energy_per_atom_eV"]) for r in bulk_ref["results"]}

    metals = {"Li": ("Li_bcc", ["Li_100", "Li_110", "Li_111"]),
              "Ag": ("Ag_fcc", ["Ag_100", "Ag_110", "Ag_111"])}

    rows = []
    notes = []
    for metal, (bulk_name, cases) in metals.items():
        bulk_out = bulk_dir / bulk_name / "OUTCAR"
        e_bulk_per_atom = None
        n_src = "none"
        if bulk_out.exists():
            try:
                natoms_b = len(read(str(bulk_dir / bulk_name / "POSCAR"), format="vasp"))
                e_bulk_per_atom = bulk_energy_from_outcar(bulk_out) / natoms_b
                n_src = "raw_outcar"
            except Exception as ex:
                notes.append("bulk parse fail %s: %s" % (bulk_out, ex))
        if e_bulk_per_atom is None:
            e_bulk_per_atom = bulk_by_phase.get(metal)
            n_src = "result.json"
        ref_val = bulk_by_phase.get(metal)
        bulk_cross = None
        if ref_val is not None and e_bulk_per_atom is not None:
            bulk_cross = ref_val - e_bulk_per_atom

        for case in cases:
            pilot_dir = pilot_dirs[metal] / case
            variants = {}
            for v in ["pilot", "k7", "k9", "vac12", "vac20", "thick4"]:
                if v == "pilot":
                    od = pilot_dir
                else:
                    od = audit_dir / metal / ("%s_%s" % (case, v))
                outcar = od / "OUTCAR"
                if not outcar.exists():
                    variants[v] = {"status": "pending_audit_data", "gamma_J_m2": None, "energy_eV": None}
                    continue
                n = len(read(str(od / "POSCAR"), format="vasp"))
                g, e, area, dE = gamma_of(outcar, n, e_bulk_per_atom, slab_energy_from_outcar)
                variants[v] = {"status": "ok", "gamma_J_m2": g, "energy_eV": e,
                               "natoms": n, "area_A2": area, "excess_eV": dE,
                               "OUTCAR_sha256": __import__("hashlib").sha256(outcar.read_bytes()).hexdigest()}
            if all(variants[v]["status"] == "ok" for v in variants):
                k_d = max(abs(variants["pilot"]["gamma_J_m2"] - variants["k7"]["gamma_J_m2"]),
                          abs(variants["k7"]["gamma_J_m2"] - variants["k9"]["gamma_J_m2"]))
                v_d = max(abs(variants["vac12"]["gamma_J_m2"] - variants["pilot"]["gamma_J_m2"]),
                          abs(variants["pilot"]["gamma_J_m2"] - variants["vac20"]["gamma_J_m2"]))
                t_d = abs(variants["pilot"]["gamma_J_m2"] - variants["thick4"]["gamma_J_m2"])
                admitted = k_d <= K_TOL and v_d <= VAC_TOL and t_d <= THICK_TOL
                status = "admitted" if admitted else "failed_audit_convergence"
                row = {"phase": metal, "case": case,
                       "gamma_pilot_J_m2": variants["pilot"]["gamma_J_m2"],
                       "gamma_k7_J_m2": variants["k7"]["gamma_J_m2"],
                       "gamma_k9_J_m2": variants["k9"]["gamma_J_m2"],
                       "gamma_vac12_J_m2": variants["vac12"]["gamma_J_m2"],
                       "gamma_vac20_J_m2": variants["vac20"]["gamma_J_m2"],
                       "gamma_thick4_J_m2": variants["thick4"]["gamma_J_m2"],
                       "max_dk_J_m2": k_d, "max_dvac_J_m2": v_d, "dthick_J_m2": t_d,
                       "tol_k_J_m2": K_TOL, "tol_vac_J_m2": VAC_TOL, "tol_thick_J_m2": THICK_TOL,
                       "production_admitted": admitted, "status": status,
                       "bulk_e_per_atom_eV": e_bulk_per_atom, "bulk_e_source": n_src,
                       "bulk_crosscheck_ref_delta_eV": bulk_cross,
                       "variants": variants}
            else:
                row = {"phase": metal, "case": case,
                       "gamma_pilot_J_m2": variants.get("pilot", {}).get("gamma_J_m2"),
                       "gamma_k7_J_m2": variants.get("k7", {}).get("gamma_J_m2"),
                       "gamma_k9_J_m2": variants.get("k9", {}).get("gamma_J_m2"),
                       "gamma_vac12_J_m2": variants.get("vac12", {}).get("gamma_J_m2"),
                       "gamma_vac20_J_m2": variants.get("vac20", {}).get("gamma_J_m2"),
                       "gamma_thick4_J_m2": variants.get("thick4", {}).get("gamma_J_m2"),
                       "max_dk_J_m2": None, "max_dvac_J_m2": None, "dthick_J_m2": None,
                       "tol_k_J_m2": K_TOL, "tol_vac_J_m2": VAC_TOL, "tol_thick_J_m2": THICK_TOL,
                       "production_admitted": False,
                       "status": "pending_audit_data" if all(v["status"] == "pending_audit_data" for v in variants.values()) else "incomplete_audit_data",
                       "bulk_e_per_atom_eV": e_bulk_per_atom, "bulk_e_source": n_src,
                       "bulk_crosscheck_ref_delta_eV": bulk_cross,
                       "variants": variants}
            rows.append(row)

    doc = {
        "stage": "phase1_metal_surface_conv_audit_v1_20261128",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "tol_J_m2": {"k": K_TOL, "vacuum": VAC_TOL, "thickness": THICK_TOL},
        "bulk_e_source_note": "bulk E0 re-derived from raw OUTCAR (primary); result.json cross-check recorded per row",
        "results": rows,
        "production_admitted": [r["case"] for r in rows if r["production_admitted"]],
        "notes": notes,
    }
    outbase.parent.mkdir(parents=True, exist_ok=True)
    (Path(str(outbase) + ".json")).write_text(json.dumps(doc, indent=2) + "\n")
    with open(str(outbase) + ".csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["phase", "case", "gamma_pilot_J_m2", "gamma_k7_J_m2", "gamma_k9_J_m2",
                    "gamma_vac12_J_m2", "gamma_vac20_J_m2", "gamma_thick4_J_m2",
                    "max_dk_J_m2", "max_dvac_J_m2", "dthick_J_m2",
                    "tol_k", "tol_vac", "tol_thick", "admitted", "status",
                    "bulk_e_per_atom_eV", "bulk_e_source"])
        for r in rows:
            w.writerow([r["phase"], r["case"], r["gamma_pilot_J_m2"], r["gamma_k7_J_m2"],
                        r["gamma_k9_J_m2"], r["gamma_vac12_J_m2"], r["gamma_vac20_J_m2"],
                        r["gamma_thick4_J_m2"], r["max_dk_J_m2"], r["max_dvac_J_m2"],
                        r["dthick_J_m2"], r["tol_k_J_m2"], r["tol_vac_J_m2"], r["tol_thick_J_m2"],
                        r["production_admitted"], r["status"], r["bulk_e_per_atom_eV"], r["bulk_e_source"]])
    md = ["# Phase-1 M4 metal-surface convergence audit (2026-11-28)", "",
          "Admission tolerances (J/m2): k<=%.2f, vacuum<=%.2f, thickness<=%.2f" % (K_TOL, VAC_TOL, THICK_TOL), ""]
    for r in rows:
        md.append("- %s %s: pilot %.4f | k7 %.4f k9 %.4f | vac12 %.4f vac20 %.4f | thick4 %.4f -> %s"
                  % (r["phase"], r["case"],
                     r["gamma_pilot_J_m2"] if r["gamma_pilot_J_m2"] is not None else -1,
                     r["gamma_k7_J_m2"] if r["gamma_k7_J_m2"] is not None else -1,
                     r["gamma_k9_J_m2"] if r["gamma_k9_J_m2"] is not None else -1,
                     r["gamma_vac12_J_m2"] if r["gamma_vac12_J_m2"] is not None else -1,
                     r["gamma_vac20_J_m2"] if r["gamma_vac20_J_m2"] is not None else -1,
                     r["gamma_thick4_J_m2"] if r["gamma_thick4_J_m2"] is not None else -1,
                     r["status"]))
    (Path(str(outbase) + ".md")).write_text("\n".join(md) + "\n")
    print(json.dumps(doc, indent=2))

if __name__ == "__main__":
    main()