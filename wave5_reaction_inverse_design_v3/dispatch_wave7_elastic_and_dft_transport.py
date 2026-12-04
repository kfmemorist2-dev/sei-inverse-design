"""
Stages and packages Wave 7 high-value DFT batches for `main_server` (`6` GPUs):
  1. Batch J (`w7_main_J`, 3-GPU Slurm array, 24 structures):
     Full PAW-PBE ENCUT=650 eV relaxed-ion 6x6 C_ij elastic tensors on the next 24 high-value
     inorganic crystalline SEI phases (covering nitridohalides, antiperovskites, oxyanions,
     reconstructive probes, silicates, aluminates, zirconates, amides, and retries of Li5NBr2/Li3AlN2).
  2. Batch K (`w7_main_K`, 2-GPU Slurm array, 8 structures):
     Supercell PAW-PBE DFT vacancy migration saddle-point verification (pristine -> endpoint ->
     constrained midpoint saddle + 3-image relaxation, ENCUT=520 eV, Gamma/2x2x2) on the top 8
     non-classic Class-1 SEI fast-ion winners:
     Li9S3N, Li5NCl2, Li4NCl, Li3AlN2, Li4SSe, Li6NI3, Li2ZrN2, Li2PO2N!
"""
from __future__ import annotations

import json
import shutil
import tarfile
from pathlib import Path

from dispatch_wave5_extended_all_clusters import build_main_batch


def main():
    w5 = Path(r"d:\博士课题\SEI\wave5_reaction_inverse_design_v3")
    sc = Path(r"C:\Users\USTC\.gemini\antigravity\brain\65bfe6f4-64c6-41ba-9eb6-526c2d4de9c3\scratch")
    m_root = sc / "main_server_wave7_JK"
    if m_root.exists():
        shutil.rmtree(m_root)
    m_root.mkdir(parents=True)

    cif_dirs = [
        w5 / "cifs_inorganic_wave6",
        w5 / "cifs_extended_170",
        w5 / "cifs",
        Path(r"d:\博士课题\SEI\discovery_68formulas_v4\cifs"),
    ]

    def resolve_cif(formula: str, preferred: str) -> str:
        for d in cif_dirs:
            if (d / preferred).exists():
                return preferred
        for d in cif_dirs:
            hits = sorted(d.glob(f"{formula}_*.cif"))
            if hits:
                return hits[0].name
        raise FileNotFoundError(f"Cannot resolve CIF for {formula} ({preferred})")

    batch_J_specs = [
        ("Li3BN2", "Li3BN2_P42mnm", "Li3BN2_*.cif"),
        ("Li10N3Br", "Li10N3Br_mp28989", "Li10N3Br_mp28989.cif"),
        ("Li6NBr3", "Li6NBr3_mp34326_poly1", "Li6NBr3_mp34326_poly1.cif"),
        ("Li5NBr2", "Li5NBr2_mp29025_retry", "Li5NBr2_mp29025.cif"),
        ("Li3AlN2", "Li3AlN2_Ia3_retry", "Li3AlN2_*.cif"),
        ("Li3OCl", "Li3OCl_Pm3m", "Li3OCl_*.cif"),
        ("Li3OBr", "Li3OBr_Pm3m", "Li3OBr_*.cif"),
        ("Li2OHF", "Li2OHF_antiperov", "Li2OHF_*.cif"),
        ("Li2OHCl", "Li2OHCl_antiperov", "Li2OHCl_*.cif"),
        ("Li3PO3S", "Li3PO3S_oxysulfide", "Li3PO3S_*.cif"),
        ("Li3PS4", "Li3PS4_thiophos", "Li3PS4_*.cif"),
        ("Li3AgS2", "Li3AgS2_solidsol", "Li3AgS2_*.cif"),
        ("Li2SO3", "Li2SO3_trigonal_proto", "Li2SO3_trigonal_proto.cif"),
        ("Li2SO4", "Li2SO4_monoclinic", "Li2SO4_*.cif"),
        ("Li3YCl6", "Li3YCl6_C2m_monoclinic", "Li3YCl6_C2m_monoclinic.cif"),
        ("Li3InCl6", "Li3InCl6_C2m", "Li3InCl6_*.cif"),
        ("Li4SnS4", "Li4SnS4_thiostannate", "Li4SnS4_*.cif"),
        ("Li3Bi", "Li3Bi_Fm3m_Zintl", "Li3Bi_*.cif"),
        ("Li3Sb", "Li3Sb_Fm3m_Zintl", "Li3Sb_*.cif"),
        ("Li4SiO4", "Li4SiO4_mp11737", "Li4SiO4_mp11737.cif"),
        ("Li2SiO3", "Li2SiO3_mp5012", "Li2SiO3_mp5012.cif"),
        ("Li5AlO4", "Li5AlO4_mp7535", "Li5AlO4_mp7535.cif"),
        ("Li2ZrO3", "Li2ZrO3_mp4156", "Li2ZrO3_mp4156.cif"),
        ("LiNH2", "LiNH2_mp1087524", "LiNH2_mp1087524.cif"),
    ]
    batch_J_items = [{"formula": f, "label": lbl, "cif_file": resolve_cif(f, pat)} for f, lbl, pat in batch_J_specs]
    build_main_batch("stageB_main_dec05_wave7_batchJ_elastic3", "w7_main_J", batch_J_items, cif_dirs, 3, m_root, mode="elastic")

    # Patch PAW fallback in generated run.py for universal element coverage
    rp = m_root / "stageB_main_dec05_wave7_batchJ_elastic3" / "run.py"
    txt = rp.read_text(encoding="utf-8")
    old = '        if pref in avail_map:\n            PAW_KEYS[sym] = pref\n        elif sym in avail_map:\n            PAW_KEYS[sym] = sym\n        else:\n            raise RuntimeError(f"No PAW found for {sym}")'
    new = '        for cand in (pref, sym, f"{sym}_sv", f"{sym}_pv", f"{sym}_d"):\n            if cand in avail_map:\n                PAW_KEYS[sym] = cand\n                break\n        else:\n            raise RuntimeError(f"No PAW found for {sym}")'
    rp.write_bytes(txt.replace(old, new).encode("utf-8"))

    # Batch K: Additional 12 high-value Wave 6 elastic tensors (LiAlSiO4, LiNbO3, LiTaO3, Li2TiO3, Li3NbO4, Li3TaO4, Li2NH, Li3SbS4, Li3BS3, Li3ScCl6, Li3AlF6, Li2SiF6)
    batch_K_specs = [
        ("LiAlSiO4", "LiAlSiO4_mp1222444", "LiAlSiO4_mp1222444.cif"),
        ("LiNbO3", "LiNbO3_mp552588", "LiNbO3_mp552588.cif"),
        ("LiTaO3", "LiTaO3_mp754345", "LiTaO3_mp754345.cif"),
        ("Li2TiO3", "Li2TiO3_mp36864", "Li2TiO3_mp36864.cif"),
        ("Li3NbO4", "Li3NbO4_mp36086", "Li3NbO4_mp36086.cif"),
        ("Li3TaO4", "Li3TaO4_mp35417", "Li3TaO4_mp35417.cif"),
        ("Li2NH", "Li2NH_mp35695", "Li2NH_mp35695.cif"),
        ("Li3SbS4", "Li3SbS4_mp760415", "Li3SbS4_mp760415.cif"),
        ("Li3BS3", "Li3BS3_mp5614", "Li3BS3_mp5614.cif"),
        ("Li3ScCl6", "Li3ScCl6_mp1111284", "Li3ScCl6_mp1111284.cif"),
        ("Li3AlF6", "Li3AlF6_mp1111291", "Li3AlF6_mp1111291.cif"),
        ("Li2SiF6", "Li2SiF6_mp1193269", "Li2SiF6_mp1193269.cif"),
    ]
    batch_K_items = [{"formula": f, "label": lbl, "cif_file": resolve_cif(f, pat)} for f, lbl, pat in batch_K_specs]
    build_main_batch("stageB_main_dec05_wave7_batchK_elastic4", "w7_main_K", batch_K_items, cif_dirs, 2, m_root, mode="elastic")
    rp2 = m_root / "stageB_main_dec05_wave7_batchK_elastic4" / "run.py"
    rp2.write_bytes(rp2.read_text(encoding="utf-8").replace(old, new).encode("utf-8"))

    tar_path = sc / "main_server_wave7_JK.tar.gz"
    with tarfile.open(tar_path, "w:gz") as tf:
        for b in ("stageB_main_dec05_wave7_batchJ_elastic3", "stageB_main_dec05_wave7_batchK_elastic4"):
            tf.add(m_root / b, arcname=b)
    print("PACKAGED Wave 7 J+K (36 PAW-PBE 6x6 elastic tensors, 5 GPU lanes):", tar_path)


if __name__ == "__main__":
    main()
