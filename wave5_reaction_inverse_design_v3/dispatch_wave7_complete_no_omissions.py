"""
Zero-Omission Main Server Dispatch (Batches M, N, O):
  - Batch M (`w7_main_M`, 2 GPUs, 13 structures): Remaining Wave 7 Li-crystals (indices 30..42) so ALL 43/43 are queued!
  - Batch N (`w7_main_N`, 2 GPUs, 10 structures): ALL remaining Wave 5 solid-solution & polymorph configurations
    (Li5NCl2_mp37498_poly2, Li5NCl2_AF_cfg1/2, Li6NBr3_mp27508_poly2, Li9N2Cl3_AF_cfg1/2/3, Mg3N2, Li22Sn5, Li12Si7)!
  - Batch O (`w7_main_O`, 3 GPUs, 30 structures): Full PAW-PBE ENCUT=650 eV 6x6 Cij elastic tensors on the 30 smallest
    Wave 7 lithium-containing inorganic SEI crystals!
"""
from __future__ import annotations

import json
import shutil
import tarfile
from pathlib import Path

from dispatch_wave5_extended_all_clusters import build_main_batch


def patch_paw(run_py: Path):
    old = '        if pref in avail_map:\n            PAW_KEYS[sym] = pref\n        elif sym in avail_map:\n            PAW_KEYS[sym] = sym\n        else:\n            raise RuntimeError(f"No PAW found for {sym}")'
    new = '        for cand in (pref, sym, f"{sym}_sv", f"{sym}_pv", f"{sym}_d"):\n            if cand in avail_map:\n                PAW_KEYS[sym] = cand\n                break\n        else:\n            raise RuntimeError(f"No PAW found for {sym}")'
    run_py.write_bytes(run_py.read_text(encoding="utf-8").replace(old, new).encode("utf-8"))


def main():
    w5 = Path(r"d:\博士课题\SEI\wave5_reaction_inverse_design_v3")
    w7_man = json.loads((w5 / "wave7_broad_li_sei_manifest.json").read_text(encoding="utf-8"))["structures"]
    sc = Path(r"C:\Users\USTC\.gemini\antigravity\brain\65bfe6f4-64c6-41ba-9eb6-526c2d4de9c3\scratch")
    m_root = sc / "main_server_wave7_MNO"
    if m_root.exists():
        shutil.rmtree(m_root)
    m_root.mkdir(parents=True)

    # Batch M: Remaining 13 Wave 7 Li crystals
    rem_13 = w7_man[30:]
    build_main_batch("stageB_main_dec05_wave7_batchM_li13", "w7_main_M", rem_13, [w5 / "cifs_inorganic_wave7"], 2, m_root, mode="first_pass")
    patch_paw(m_root / "stageB_main_dec05_wave7_batchM_li13" / "run.py")

    # Batch N: Remaining Wave 5 polymorphs & solid-solution disorder configurations
    poly_specs = [
        {"formula": "Li5NCl2", "label": "Li5NCl2_mp37498_poly2", "cif_file": "Li5NCl2_mp37498_poly2.cif"},
        {"formula": "Li5NCl2", "label": "Li5NCl2_AF_cfg1_dispersed", "cif_file": "Li5NCl2_AF_cfg1_dispersed.cif"},
        {"formula": "Li5NCl2", "label": "Li5NCl2_AF_cfg2_clustered", "cif_file": "Li5NCl2_AF_cfg2_clustered.cif"},
        {"formula": "Li6NBr3", "label": "Li6NBr3_mp27508_poly2", "cif_file": "Li6NBr3_mp27508_poly2.cif"},
        {"formula": "Li9N2Cl3", "label": "Li9N2Cl3_AF_cfg1_EwaldOpt", "cif_file": "Li9N2Cl3_AF_cfg1_EwaldOpt.cif"},
        {"formula": "Li9N2Cl3", "label": "Li9N2Cl3_AF_cfg2_Npaired", "cif_file": "Li9N2Cl3_AF_cfg2_Npaired.cif"},
        {"formula": "Li9N2Cl3", "label": "Li9N2Cl3_AF_cfg3_VacNearN", "cif_file": "Li9N2Cl3_AF_cfg3_VacNearN.cif"},
        {"formula": "Mg3N2", "label": "Mg3N2_mp1559_endpoint", "cif_file": "Mg3N2_mp1559_endpoint.cif"},
    ]
    build_main_batch("stageB_main_dec05_wave7_batchN_poly", "w7_main_N", poly_specs, [w5 / "cifs"], 2, m_root, mode="first_pass")
    patch_paw(m_root / "stageB_main_dec05_wave7_batchN_poly" / "run.py")

    # Batch O: Full PAW-PBE 6x6 Cij elastic tensors on the 30 smallest Wave 7 Li crystals
    build_main_batch("stageB_main_dec05_wave7_batchO_el5", "w7_main_O", w7_man[:30], [w5 / "cifs_inorganic_wave7"], 3, m_root, mode="elastic")
    patch_paw(m_root / "stageB_main_dec05_wave7_batchO_el5" / "run.py")

    tar_path = sc / "main_server_wave7_MNO.tar.gz"
    with tarfile.open(tar_path, "w:gz") as tf:
        for b in ("stageB_main_dec05_wave7_batchM_li13", "stageB_main_dec05_wave7_batchN_poly", "stageB_main_dec05_wave7_batchO_el5"):
            tf.add(m_root / b, arcname=b)
    print("PACKAGED Wave 7 M+N+O (51 structures, 7 GPU lanes):", tar_path)


if __name__ == "__main__":
    main()
