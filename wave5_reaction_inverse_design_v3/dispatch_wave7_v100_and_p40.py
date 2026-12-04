"""
Packages Wave 7 broad lithium-containing inorganic crystalline SEI structures across ALL 3 clusters:
  1. V100 (veeke002, 3x Tesla V100): ALL newly fetched Wave 7 structures + 12 coherent heterointerface W_sep!
  2. P40 (aiserver, 2x Tesla P40): All PAW-ready {Li_sv,F,O,N,P,S,Ag} Wave 7 structures (`w7_p40_b4`)!
  3. main_server (battery-server): Batch L (`w7_main_L`, 3-GPU array) of the 30 smallest Wave 7 Li-crystals!
"""
from __future__ import annotations

import json
import shutil
import tarfile
import zipfile
from pathlib import Path

from dispatch_wave5_extended_all_clusters import build_main_batch
from stage_main_server_wave5_batches import cif_to_poscar_and_kmesh


def main():
    w5 = Path(r"d:\博士课题\SEI\wave5_reaction_inverse_design_v3")
    w7_man = json.loads((w5 / "wave7_broad_li_sei_manifest.json").read_text(encoding="utf-8"))["structures"]
    sc = Path(r"C:\Users\USTC\.gemini\antigravity\brain\65bfe6f4-64c6-41ba-9eb6-526c2d4de9c3\scratch")

    # 1. V100 bundle (Wave 7 structures + heterointerface W_sep script)
    v100_man = [
        {
            "label": it["label"], "formula": it["formula"], "source": f"MP_OPTIMADE:{it['mp_id']}",
            "gpu_slot": f"V100-{i % 3}", "priority": "Wave7_Broad_Li_SEI", "family": "solid_state_li_crystalline_sei",
            "nsites": it["nsites"], "cif_file": it["cif_file"], "configuration_type": "real_ordered_polymorph",
        }
        for i, it in enumerate(w7_man)
    ]
    v_zip = sc / "wave7_v100_bundle.zip"
    with zipfile.ZipFile(v_zip, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("wave5_structure_manifest.json", json.dumps({"total_structures": len(v100_man), "structures": v100_man}, indent=2))
        zf.write(w5 / "run_wave5_v100_3gpu_and_grand_potential.py", arcname="run_wave5_v100_3gpu_and_grand_potential.py")
        zf.write(w5 / "run_wave7_heterointerface_wsep_v100.py", arcname="run_wave7_heterointerface_wsep_v100.py")
        for it in w7_man:
            zf.write(w5 / "cifs_inorganic_wave7" / it["cif_file"], arcname=f"cifs/{it['cif_file']}")
    print("V100_W7_ZIP:", v_zip, "| structures:", len(v100_man))

    # 2. P40 PAW-ready batch 4
    p40_items = [it for it in w7_man if it["p40_paw_ready"]]
    p40_tar = sc / "wave7_p40_batch4.tar.gz"
    if p40_items:
        p40_tmp = sc / "p40_w7_tmp"
        if p40_tmp.exists():
            shutil.rmtree(p40_tmp)
        (p40_tmp / "poscars").mkdir(parents=True)
        for it in p40_items:
            pos_b, _, _, _ = cif_to_poscar_and_kmesh(w5 / "cifs_inorganic_wave7" / it["cif_file"], it["label"])
            (p40_tmp / "poscars" / f"{it['label']}.POSCAR").write_bytes(pos_b)
        runner_txt = (w5 / "p40_vasp_staging" / "run_wave5_p40_vasp.py").read_text(encoding="utf-8").replace("wave5_p40_vasp_v3", "wave7_p40_batch4")
        (p40_tmp / "run_wave5_p40_vasp.py").write_bytes(runner_txt.replace("\r\n", "\n").encode("utf-8"))
        sbatch_txt = (w5 / "p40_vasp_staging" / "submit_wave5_p40.sbatch").read_text(encoding="utf-8").replace("wave5_p40_vasp_v3", "wave7_p40_batch4").replace("wave5_p40", "w7_p40_b4")
        (p40_tmp / "submit_wave5_p40.sbatch").write_bytes(sbatch_txt.replace("\r\n", "\n").encode("utf-8"))
        with tarfile.open(p40_tar, "w:gz") as tf:
            for f in [p40_tmp / "run_wave5_p40_vasp.py", p40_tmp / "submit_wave5_p40.sbatch"] + list((p40_tmp / "poscars").glob("*.POSCAR")):
                tf.add(f, arcname=str(f.relative_to(p40_tmp)))
    print("P40_W7_TAR:", p40_tar, "| PAW-ready:", [it["formula"] for it in p40_items])

    # 3. main_server Batch L (30 smallest Wave 7 Li-crystals, 3-GPU array, with universal PAW fallback)
    m_root = sc / "main_server_wave7_L"
    if m_root.exists():
        shutil.rmtree(m_root)
    m_root.mkdir(parents=True)
    build_main_batch("stageB_main_dec05_wave7_batchL_li30", "w7_main_L", w7_man[:30], [w5 / "cifs_inorganic_wave7"], 3, m_root, mode="first_pass")
    rp = m_root / "stageB_main_dec05_wave7_batchL_li30" / "run.py"
    old = '        if pref in avail_map:\n            PAW_KEYS[sym] = pref\n        elif sym in avail_map:\n            PAW_KEYS[sym] = sym\n        else:\n            raise RuntimeError(f"No PAW found for {sym}")'
    new = '        for cand in (pref, sym, f"{sym}_sv", f"{sym}_pv", f"{sym}_d"):\n            if cand in avail_map:\n                PAW_KEYS[sym] = cand\n                break\n        else:\n            raise RuntimeError(f"No PAW found for {sym}")'
    rp.write_bytes(rp.read_text(encoding="utf-8").replace(old, new).encode("utf-8"))
    tar_main = sc / "main_server_wave7_L.tar.gz"
    with tarfile.open(tar_main, "w:gz") as tf:
        tf.add(m_root / "stageB_main_dec05_wave7_batchL_li30", arcname="stageB_main_dec05_wave7_batchL_li30")
    print("MAIN_W7_L_TAR:", tar_main, "| count:", min(30, len(w7_man)))


if __name__ == "__main__":
    main()
