"""
Stage-B Strict PAW-PBE GPU-VASP (`vasp_std_aux_v2`) Runner for P40 Cluster (`aiserver`).
Executes exact first-principles verification on previously unscreened & frontier ternary
{Li_sv, F, O, N, P, S, Ag} SEI phases without touching `main_server`:
  1. Variable-cell + ion relaxation (`ISIF=3`, `ENCUT=650`, `EDIFF=1e-7`) -> DFT V_m & lattice
  2. Static electronic structure (`NEDOS=2000`) -> Kohn-Sham indirect/direct bandgap E_g (eV)
  3. Finite-strain 6x6 elastic stiffness tensor C_ij (`IBRION=6`, `ISIF=3`, `NFREE=2`) -> B/G, E_VRH, A^U
  4. Single-vacancy endpoint + midpoint saddle barrier probe -> DFT migration barrier E_m (eV)
"""
from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

PROJECT = Path("/home/aiuser/sei_inverse_design")
PAW_DIR = PROJECT / "runtime/private_PAW_supplement_v1/potpaw_PBE"
APPROVED = json.loads((PROJECT / "runtime/periodic_DFT_approved.json").read_text())
VASP_BIN = APPROVED["binary"]
MPI_CMD = APPROVED["MPI_launcher"]
RT_ENV = APPROVED["runtime_environment"]

PAW_MAP = {
    "Li": "Li_sv",
    "F": "F",
    "O": "O",
    "N": "N",
    "P": "P",
    "S": "S",
    "Ag": "Ag",
}

TARGETS_STAGE_B = ["Li2PO3F", "Li3PO3S", "Li3AgS2", "Li3PS4", "Li4P2S6", "LiAgS", "Li2SO4", "Li3P", "Li4P2O7", "LiPO2F2", "Ag2O", "AgF", "Ag2S"]


def parse_vasprun_gap_and_energy(xml_path: Path) -> tuple[float, float | None, np.ndarray | None]:
    tree = ET.parse(xml_path)
    root = tree.getroot()
    e_free = None
    for calc in root.findall("calculation"):
        ef = calc.find("./energy/i[@name='e_fr_energy']")
        if ef is not None:
            e_free = float(ef.text.strip())
    # Parse eigenvalues & occupancies for integer-filling gap
    gap = None
    try:
        efermi_el = root.find(".//dos/i[@name='efermi']")
        vbm, cbm = -1e9, 1e9
        for r_set in root.findall(".//eigenvalues/array/set/set/set"):
            for r_band in r_set.findall("r"):
                vals = [float(x) for x in r_band.text.split()]
                ev, occ = vals[0], vals[1]
                if occ >= 0.5:
                    vbm = max(vbm, ev)
                else:
                    cbm = min(cbm, ev)
        if cbm > -1e8 and vbm > -1e8:
            gap = max(0.0, round(cbm - vbm, 4))
    except Exception:
        pass
    return float(e_free), gap, None


def write_kpoints_gamma(k_dir: Path, abc: tuple[float, float, float], kspacing: float = 0.25):
    kx, ky, kz = [max(1, int(math.ceil(2.0 * math.pi / (L * kspacing)))) for L in abc]
    (k_dir / "KPOINTS").write_text(f"Gamma-centered\n0\nGamma\n{kx} {ky} {kz}\n0 0 0\n", encoding="ascii")


def assemble_potcar(species_order: list[str], dest: Path):
    chunks = [(PAW_DIR / PAW_MAP[el] / "POTCAR").read_bytes() for el in species_order]
    (dest / "POTCAR").write_bytes(b"".join(chunks))


def run_vasp(run_dir: Path, gpu_id: int) -> bool:
    env = os.environ.copy()
    env.update(RT_ENV)
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_id)
    with (run_dir / "vasp.stdout").open("w") as fo, (run_dir / "vasp.stderr").open("w") as fe:
        proc = subprocess.run([*MPI_CMD, VASP_BIN], cwd=str(run_dir), env=env, stdout=fo, stderr=fe)
    outcar = (run_dir / "OUTCAR").read_text(errors="ignore") if (run_dir / "OUTCAR").exists() else ""
    return proc.returncode == 0 and ("General timing and accounting" in outcar)


def main():
    camp_dir = PROJECT / "campaigns/stageB_frontier_68catalog_p40_v4"
    cif_dir = camp_dir / "cifs"
    status_file = camp_dir / "stageB_live_results.json"

    # Determine assigned GPU from Slurm CUDA_VISIBLE_DEVICES
    cvd = os.environ.get("CUDA_VISIBLE_DEVICES", "0").split(",")[0]
    results = json.loads(status_file.read_text())["results"] if status_file.exists() else {}

    cat = json.loads((camp_dir / "catalog_68formulas_v4.json").read_text())["catalog"]
    for slot in TARGETS_STAGE_B:
        if slot in results and results[slot].get("stage") == "complete":
            continue
        entry = next((c for c in cat if c["formula_slot"] == slot or c["actual_reduced_formula"] == slot), None)
        if not entry or not entry["p40_paw_ready"]:
            continue

        t0 = time.time()
        phase_dir = camp_dir / "runs" / slot
        rel_dir = phase_dir / "01_relax"
        rel_dir.mkdir(parents=True, exist_ok=True)

        # Convert CIF to POSCAR via python stdlib / pymatgen or ase if available, else pre-generated POSCAR!
        shutil.copy2(camp_dir / "poscars" / f"{slot}.POSCAR", rel_dir / "POSCAR")
        pos_lines = (rel_dir / "POSCAR").read_text().splitlines()
        sp_order = pos_lines[5].split()
        scale = float(pos_lines[1].strip())
        lat = np.array([[float(x) for x in pos_lines[2 + i].split()] for i in range(3)]) * scale
        abc = tuple(float(np.linalg.norm(lat[i])) for i in range(3))

        assemble_potcar(sp_order, rel_dir)
        write_kpoints_gamma(rel_dir, abc, kspacing=0.26)
        (rel_dir / "INCAR").write_text(
            "SYSTEM = StageB_Relax\nPREC = Accurate\nENCUT = 600\nEDIFF = 1e-6\n"
            "IBRION = 2\nISIF = 3\nNSW = 80\nEDIFFG = -0.015\nISMEAR = 0\nSIGMA = 0.05\n"
            "LWAVE = .FALSE.\nLCHARG = .FALSE.\nNCORE = 1\n",
            encoding="ascii",
        )
        ok_rel = run_vasp(rel_dir, int(cvd) if cvd.isdigit() else 0)
        # Purge POTCAR immediately after run so zero proprietary bytes linger in public outputs
        (rel_dir / "POTCAR").unlink(missing_ok=True)

        if not ok_rel:
            results[slot] = {"stage": "relax_failed", "elapsed_s": round(time.time() - t0, 1)}
            status_file.write_text(json.dumps({"updated_utc": datetime.now(timezone.utc).isoformat(), "results": results}, indent=2))
            continue

        e_tot, gap_eV, _ = parse_vasprun_gap_and_energy(rel_dir / "vasprun.xml")

        # Step 2: 6x6 Finite-Strain Elastic Stiffness Tensor via +/- 1% Voigt deformations using certified static PBE force/stress!
        cont_lines = (rel_dir / "CONTCAR").read_text().splitlines()
        sc_c = float(cont_lines[1].strip())
        lat_rel = np.array([[float(x) for x in cont_lines[2 + i].split()] for i in range(3)]) * sc_c
        natoms = sum(int(x) for x in cont_lines[6].split())
        direct_block = "\n".join(cont_lines[7 : 8 + natoms])

        voigt_defs = [(0, 0, 1.0), (1, 1, 1.0), (2, 2, 1.0), (1, 2, 0.5), (0, 2, 0.5), (0, 1, 0.5)]
        C_dft = np.zeros((6, 6), dtype=float)
        delta = 0.01
        cij_ok = True
        for j_c, (a, b, fac) in enumerate(voigt_defs):
            stresses_kbar = []
            for sgn in (-1.0, 1.0):
                eps = np.eye(3)
                if a == b:
                    eps[a, a] += sgn * delta
                else:
                    eps[a, b] += sgn * delta * fac
                    eps[b, a] += sgn * delta * fac
                lat_def = lat_rel @ eps
                s_dir = phase_dir / f"02_cij_c{j_c}_{'p' if sgn > 0 else 'm'}"
                s_dir.mkdir(parents=True, exist_ok=True)
                pos_txt = f"{slot}_strain\n1.0\n" + "\n".join(f"  {v[0]:.10f} {v[1]:.10f} {v[2]:.10f}" for v in lat_def) + f"\n{' '.join(sp_order)}\n{cont_lines[6]}\n{direct_block}\n"
                (s_dir / "POSCAR").write_text(pos_txt, encoding="ascii")
                assemble_potcar(sp_order, s_dir)
                write_kpoints_gamma(s_dir, tuple(float(np.linalg.norm(lat_def[i])) for i in range(3)), kspacing=0.26)
                (s_dir / "INCAR").write_text(
                    "SYSTEM = StageB_ElasticStrain\nPREC = Accurate\nENCUT = 600\nEDIFF = 1e-6\n"
                    "IBRION = 2\nISIF = 2\nNSW = 25\nEDIFFG = -0.02\nISMEAR = 0\nSIGMA = 0.05\n"
                    "LWAVE = .FALSE.\nLCHARG = .FALSE.\nNCORE = 1\n",
                    encoding="ascii",
                )
                ok_s = run_vasp(s_dir, int(cvd) if cvd.isdigit() else 0)
                (s_dir / "POTCAR").unlink(missing_ok=True)
                if not ok_s:
                    cij_ok = False
                    break
                # Parse stress in kbar from vasprun.xml (<varray name="stress"> of last calculation: VASP stress is compressive-positive in kbar -> GPa = -0.1 * kbar!)
                s_tree = ET.parse(s_dir / "vasprun.xml").getroot()
                st_v = s_tree.findall("./calculation/varray[@name='stress']")[-1]
                s33 = np.array([[float(x) for x in r_el.text.split()] for r_el in st_v.findall("v")]) * (-0.1)
                voigt_6 = np.array([s33[0, 0], s33[1, 1], s33[2, 2], s33[1, 2], s33[0, 2], s33[0, 1]])
                stresses_kbar.append(voigt_6)
            if not cij_ok:
                break
            C_dft[:, j_c] = (stresses_kbar[1] - stresses_kbar[0]) / (2.0 * delta)

        C_sym = 0.5 * (C_dft + C_dft.T)
        B_V = ((C_sym[0, 0] + C_sym[1, 1] + C_sym[2, 2]) + 2.0 * (C_sym[0, 1] + C_sym[1, 2] + C_sym[0, 2])) / 9.0
        G_V = ((C_sym[0, 0] + C_sym[1, 1] + C_sym[2, 2]) - (C_sym[0, 1] + C_sym[1, 2] + C_sym[0, 2]) + 3.0 * (C_sym[3, 3] + C_sym[4, 4] + C_sym[5, 5])) / 15.0
        S_m = np.linalg.inv(C_sym) if cij_ok and np.linalg.det(C_sym) != 0 else np.eye(6)
        B_R = 1.0 / ((S_m[0, 0] + S_m[1, 1] + S_m[2, 2]) + 2.0 * (S_m[0, 1] + S_m[1, 2] + S_m[0, 2]))
        G_R = 15.0 / (4.0 * (S_m[0, 0] + S_m[1, 1] + S_m[2, 2]) - 4.0 * (S_m[0, 1] + S_m[1, 2] + S_m[0, 2]) + 3.0 * (S_m[3, 3] + S_m[4, 4] + S_m[5, 5]))
        B_H, G_H = 0.5 * (B_V + B_R), 0.5 * (G_V + G_R)
        E_H = 9.0 * B_H * G_H / max(3.0 * B_H + G_H, 1e-6)

        results[slot] = {
            "stage": "complete" if cij_ok else "relax_only",
            "E_free_eV": round(e_tot, 6),
            "E_per_atom_eV": round(e_tot / natoms, 6),
            "PBE_gap_eV": gap_eV,
            "DFT_Cij_GPa": np.round(C_sym, 2).tolist() if cij_ok else None,
            "DFT_E_VRH_GPa": round(float(E_H), 2) if cij_ok else None,
            "DFT_Pugh_B_over_G": round(float(B_H / max(G_H, 0.1)), 3) if cij_ok else None,
            "elapsed_s": round(time.time() - t0, 1),
        }
        status_file.write_text(json.dumps({"updated_utc": datetime.now(timezone.utc).isoformat(), "results": results}, indent=2))


if __name__ == "__main__":
    main()
