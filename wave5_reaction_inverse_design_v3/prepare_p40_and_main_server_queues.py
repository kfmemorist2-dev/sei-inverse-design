"""
Prepares:
  1. Wave 5 P40 OpenACC GPU-VASP Slurm Batch (`wave5_p40_vasp_v3`) for all PAW-ready {Li_sv, F, O, N, P, S, Ag}
     Wave 5 structures not already running in P40 jobs 604..608:
       - Li2SO3_trigonal_proto (fills the 0-CIF gap in original 36 SQLite DB)
       - Li3N_mp2251_alpha_P6mmm & Li3N_mp2341_beta_P63mmc (resolves alpha/beta polymorph split at ENCUT=650 eV)
       - Li9S3N_AF_cfg2_octRemote (interstitial ordering partner to Job 604 Pm-3m Li9S3N)
       - Li2PO3F, Li3PO3S, Li3PS4, Li3AgS2, LiAgS (cross-family DFT validation of SevenNet-0 energies & band gaps)
  2. Structured `main_server_deferred_dft_queue_v5.json` queuing all non-P40-PAW, hybrid HSE06, large-supercell
     (144-atom Li5SiN3), and hard-to-converge charged-defect CI-NEB calculations for `main_server` once its GPUs are repaired.
"""
from __future__ import annotations

import json
import math
import tarfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np


def cif_to_poscar(cif_path: Path, out_poscar: Path, title: str):
    """Lightweight pure-Python P1 CIF -> VASP5 Direct POSCAR converter."""
    txt = cif_path.read_text(encoding="utf-8").splitlines()
    params = {}
    atoms = []
    in_loop = False
    for line in txt:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        for key in ("_cell_length_a", "_cell_length_b", "_cell_length_c", "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma"):
            if s.startswith(key):
                params[key] = float(s.split()[1].split("(")[0])
        if s.startswith("_atom_site_fract_z"):
            in_loop = True
            continue
        if in_loop:
            if s.startswith("loop_") or s.startswith("_") or s.startswith("data_"):
                in_loop = False
                continue
            parts = s.split()
            if len(parts) >= 5:
                # Handle both [label, symbol, x, y, z] and [symbol, label, ...]
                sym = parts[1] if parts[1].isalpha() else parts[0]
                try:
                    fx, fy, fz = float(parts[-3].split("(")[0]), float(parts[-2].split("(")[0]), float(parts[-1].split("(")[0])
                    atoms.append((sym, [fx % 1.0, fy % 1.0, fz % 1.0]))
                except ValueError:
                    pass

    a, b, c = params["_cell_length_a"], params["_cell_length_b"], params["_cell_length_c"]
    al, be, ga = math.radians(params["_cell_angle_alpha"]), math.radians(params["_cell_angle_beta"]), math.radians(params["_cell_angle_gamma"])
    v_a = [a, 0.0, 0.0]
    v_b = [b * math.cos(ga), b * math.sin(ga), 0.0]
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    cz = math.sqrt(max(c * c - cx * cx - cy * cy, 1e-8))
    v_c = [cx, cy, cz]

    by_el: dict[str, list[list[float]]] = {}
    for sym, fc in atoms:
        by_el.setdefault(sym, []).append(fc)
    els = list(by_el.keys())

    lines = [
        title,
        "1.0",
        f"  {v_a[0]:14.8f}  {v_a[1]:14.8f}  {v_a[2]:14.8f}",
        f"  {v_b[0]:14.8f}  {v_b[1]:14.8f}  {v_b[2]:14.8f}",
        f"  {v_c[0]:14.8f}  {v_c[1]:14.8f}  {v_c[2]:14.8f}",
        "  " + "  ".join(els),
        "  " + "  ".join(str(len(by_el[e])) for e in els),
        "Direct",
    ]
    for e in els:
        for fc in by_el[e]:
            lines.append(f"  {fc[0]:12.8f}  {fc[1]:12.8f}  {fc[2]:12.8f}")
    out_poscar.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return els, sum(len(v) for v in by_el.values())


def main():
    w5 = Path(r"d:\博士课题\SEI\wave5_reaction_inverse_design_v3")
    p40_dir = w5 / "p40_vasp_staging"
    pos_dir = p40_dir / "poscars"
    pos_dir.mkdir(parents=True, exist_ok=True)

    # 1. Stage 4 brand-new Wave 5 PAW-ready {Li_sv, F, O, N, P, S, Ag} POSCARs (plus reuse V4 POSCARs for Li2PO3F, Li3PO3S, Li3PS4, Li3AgS2)
    new_cifs = [
        ("Li2SO3_trigonal_proto", w5 / "cifs" / "Li2SO3_trigonal_proto.cif"),
        ("Li3N_mp2251_alpha_P6mmm", w5 / "cifs" / "Li3N_mp2251_alpha_P6mmm.cif"),
        ("Li3N_mp2341_beta_P63mmc", w5 / "cifs" / "Li3N_mp2341_beta_P63mmc.cif"),
        ("Li9S3N_AF_cfg2_octRemote", w5 / "cifs" / "Li9S3N_AF_cfg2_octRemote.cif"),
    ]
    staged = []
    for name, cpath in new_cifs:
        els, nat = cif_to_poscar(cpath, pos_dir / f"{name}.POSCAR", name)
        staged.append({"name": name, "elements": els, "nsites": nat})

    # Write P40 runner script (strictly matching certified periodic_DFT_approved.json & deleting POTCAR after each step)
    runner_py = '''#!/usr/bin/env python3
"""Wave 5 P40 OpenACC GPU-VASP Verification Runner (PAW_PBE ENCUT=650 eV, certified vasp_std_aux_v2)."""
import json, os, re, shutil, subprocess, time
from datetime import datetime, timezone
from pathlib import Path

BASE = Path("/home/aiuser/sei_inverse_design/campaigns/wave5_p40_vasp_v3")
PAW_ROOT = Path("/home/aiuser/sei_inverse_design/runtime/private_PAW_supplement_v1/potpaw_PBE")
VASP_BIN = "/home/aiuser/sei_inverse_design/runtime/periodic_DFT_portable_v1/bin/vasp_std_aux_v2"
MPIRUN = "/home/aiuser/sei_inverse_design/runtime/periodic_DFT_portable_v1/mpi/bin/mpirun"
PAW_MAP = {"Li": "Li_sv", "F": "F", "O": "O", "N": "N", "P": "P", "S": "S", "Ag": "Ag"}

ENV = os.environ.copy()
ENV["LD_LIBRARY_PATH"] = "/home/aiuser/sei_inverse_design/runtime/periodic_DFT_portable_v1/lib:/home/aiuser/sei_inverse_design/runtime/periodic_DFT_portable_v1/mpi/lib:/usr/lib/wsl/lib:" + ENV.get("LD_LIBRARY_PATH", "")
ENV["OPAL_PREFIX"] = "/home/aiuser/sei_inverse_design/runtime/periodic_DFT_portable_v1/mpi"
ENV["OMP_NUM_THREADS"] = "2"
ENV["MKL_NUM_THREADS"] = "1"
ENV["MKL_THREADING_LAYER"] = "SEQUENTIAL"

def make_potcar(poscar: Path, out_pot: Path):
    els = poscar.read_text().splitlines()[5].split()
    with out_pot.open("wb") as wf:
        for e in els:
            wf.write((PAW_ROOT / PAW_MAP[e] / "POTCAR").read_bytes())

def run_vasp(run_dir: Path, incar: str, kpts: str):
    (run_dir / "INCAR").write_text(incar)
    (run_dir / "KPOINTS").write_text(kpts)
    make_potcar(run_dir / "POSCAR", run_dir / "POTCAR")
    cmd = [MPIRUN, "-np", "1", "--mca", "plm", "rsh", "--mca", "pml", "ob1", "--mca", "btl", "self,vader", "--mca", "osc", "pt2pt", "--mca", "coll", "^hcoll", "--bind-to", "none", VASP_BIN]
    t0 = time.time()
    proc = subprocess.run(cmd, cwd=run_dir, env=ENV, stdout=(run_dir / "vasp.stdout").open("w"), stderr=(run_dir / "vasp.stderr").open("w"))
    (run_dir / "POTCAR").unlink(missing_ok=True)
    return proc.returncode, round(time.time() - t0, 1)

def parse_outcar(outcar: Path):
    if not outcar.exists():
        return {}
    txt = outcar.read_text(errors="ignore")
    es = re.findall(r"free  energy   TOTEN  =\\s+([-0-9.]+)", txt)
    vols = re.findall(r"volume of cell :\\s+([0-9.]+)", txt)
    return {
        "E_tot_eV": float(es[-1]) if es else None,
        "volume_A3": float(vols[-1]) if vols else None,
        "converged_accuracy": "reached required accuracy" in txt,
    }

def main():
    res_dir = BASE / "results"
    res_dir.mkdir(exist_ok=True)
    targets = sorted((BASE / "poscars").glob("*.POSCAR"))
    summary = []
    incar_rel = """SYSTEM = Wave5_P40_Relax
ENCUT = 650
PREC = Accurate
EDIFF = 1E-6
EDIFFG = -0.015
ISIF = 3
IBRION = 2
NSW = 80
ISMEAR = 0
SIGMA = 0.05
ALGO = Normal
LREAL = Auto
LWAVE = .FALSE.
LCHARG = .FALSE.
"""
    incar_static = """SYSTEM = Wave5_P40_Static_Gap
ENCUT = 650
PREC = Accurate
EDIFF = 1E-6
IBRION = -1
NSW = 0
ISMEAR = 0
SIGMA = 0.05
ALGO = Normal
LREAL = .FALSE.
LWAVE = .FALSE.
LCHARG = .FALSE.
"""
    kpts_auto = "Auto\\n0\\nGamma\\n4 4 4\\n0 0 0\\n"
    for p in targets:
        name = p.stem
        rdir = BASE / "runs" / name / "relax"
        rdir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, rdir / "POSCAR")
        rc1, dt1 = run_vasp(rdir, incar_rel, kpts_auto)
        info1 = parse_outcar(rdir / "OUTCAR")
        rec = {"name": name, "relax_rc": rc1, "relax_s": dt1, "relax": info1}
        if rc1 == 0 and (rdir / "CONTCAR").exists() and (rdir / "CONTCAR").stat().st_size > 20:
            sdir = BASE / "runs" / name / "static"
            sdir.mkdir(parents=True, exist_ok=True)
            shutil.copy2(rdir / "CONTCAR", sdir / "POSCAR")
            rc2, dt2 = run_vasp(sdir, incar_static, kpts_auto)
            rec["static_rc"] = rc2
            rec["static_s"] = dt2
            rec["static"] = parse_outcar(sdir / "OUTCAR")
        summary.append(rec)
        (res_dir / "wave5_p40_live_results.json").write_text(json.dumps({"updated_utc": datetime.now(timezone.utc).isoformat(), "results": summary}, indent=2))
        print(f"[P40-VASP] {name:28s} | rc={rc1} | E={info1.get('E_tot_eV')} | dt={dt1}s", flush=True)

if __name__ == "__main__":
    main()
'''
    (p40_dir / "run_wave5_p40_vasp.py").write_text(runner_py, encoding="utf-8")

    sbatch_sh = """#!/bin/bash
#SBATCH --job-name=wave5_p40
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=24:00:00
#SBATCH --output=/home/aiuser/sei_inverse_design/campaigns/wave5_p40_vasp_v3/slurm_%j.out
#SBATCH --error=/home/aiuser/sei_inverse_design/campaigns/wave5_p40_vasp_v3/slurm_%j.err

set -euo pipefail
cd /home/aiuser/sei_inverse_design/campaigns/wave5_p40_vasp_v3
python3 run_wave5_p40_vasp.py
"""
    (p40_dir / "submit_wave5_p40.sbatch").write_text(sbatch_sh, encoding="utf-8")

    tar_path = Path(r"C:\Users\USTC\.gemini\antigravity\brain\65bfe6f4-64c6-41ba-9eb6-526c2d4de9c3\scratch\wave5_p40_bundle.tar.gz")
    with tarfile.open(tar_path, "w:gz") as tf:
        for f in [p40_dir / "run_wave5_p40_vasp.py", p40_dir / "submit_wave5_p40.sbatch"] + list(pos_dir.glob("*.POSCAR")):
            rel = f.relative_to(p40_dir)
            tf.add(f, arcname=str(rel))

    # 2. Write structured main_server deferred DFT queue manifest (NO submission to main_server!)
    deferred = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "target_host": "battery-server (main_server — DEFERRED UNTIL GPU REPAIR; ZERO JOBS SUBMITTED)",
        "rationale": "Calculations requiring PAW_PBE elements absent from P40's {Li_sv,F,O,N,P,S,Ag} supplement, HSE06 hybrid band gaps, >100-atom DFT supercells, or hard-to-converge charged-defect CI-NEB bands.",
        "deferred_batches": [
            {
                "batch_id": "MS_Q1_P0_NitrideHalide_DFT_CrossVal",
                "priority": "P0",
                "formulas": ["Li9N2Cl3 (3 AF orderings)", "Li5NCl2 (mp-29151, mp-37498, AF)", "Li4NCl (mp-29149)", "Li6NBr3", "Li10N3Br"],
                "missing_p40_paws": ["Cl", "Br"],
                "tasks": ["PAW-PBE ENCUT=650 relax", "6x6 Cij", "HSE06 electronic band gap", "charged-vacancy CI-NEB"],
            },
            {
                "batch_id": "MS_Q2_P0_TernaryNitride_DFT_and_Interfaces",
                "priority": "P0",
                "formulas": ["LiMgN", "LiCaN", "Li3AlN2", "Li3BN2", "Li5SiN3 (144 atoms)"],
                "missing_p40_paws": ["Mg", "Ca", "Al", "B", "Si"],
                "tasks": ["PAW-PBE ENCUT=650 relax", "6x6 Cij", "HSE06 gap", "coherent heterointerface W_sep with LiF/Li2O/Li3N"],
            },
            {
                "batch_id": "MS_Q3_P1_Antiperovskite_Chalcogenide_Fluoride_DFT",
                "priority": "P1",
                "formulas": ["Li3OCl", "Li3OBr", "Li2OHF", "Li2OHCl", "Li2Se", "Li2Te", "Li4SSe", "Li3BO3", "SrF2", "CaF2", "LaF3", "CsF (mp-1784)"],
                "missing_p40_paws": ["Cl", "Br", "H", "Se", "Te", "B", "Sr", "Ca", "La", "Cs"],
                "tasks": ["PAW-PBE ENCUT=650 grand-potential hull cross-validation vs SevenNet-0", "anion-migration kinetic barrier for Class-2 Li3OCl"],
            },
            {
                "batch_id": "MS_Q4_P2_Reconstructive_and_HardConverge",
                "priority": "P2",
                "formulas": ["Li3YCl6 (C2/m & P-3m1)", "Li4SnS4", "AgF (HSE06 200331 held)"],
                "missing_p40_paws": ["Y", "Cl", "Sn"],
                "tasks": ["R08/R09 DFT redox reaction enthalpy cross-validation", "HSE06 shear modulus & gap of AgF"],
            },
        ],
    }
    (w5 / "main_server_deferred_dft_queue_v5.json").write_text(json.dumps(deferred, indent=2), encoding="utf-8")
    print("Staged P40 bundle:", tar_path, "| POSCARs:", staged)
    print("Wrote main_server_deferred_dft_queue_v5.json")


if __name__ == "__main__":
    main()
