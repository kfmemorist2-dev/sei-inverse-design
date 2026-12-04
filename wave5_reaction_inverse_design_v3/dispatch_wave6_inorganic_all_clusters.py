"""
Packages Wave 6 (48 new solid-state inorganic crystalline SEI phases, nsites <= 32, zero organics)
+ Batch I (12 new PAW-PBE 6x6 elastic tensors) across ALL THREE clusters:
  1. main_server (RTX 4090s): Batch G (24 structures, 3 GPUs), Batch H (24 structures, 2 GPUs),
     Batch I (12 PAW-PBE elastic tensors, 2 GPUs) -> 7 new RTX 4090 lanes!
  2. V100 (veeke002, 3x Tesla V100): 48 Wave 6 structures sharded across V100-0/1/2!
  3. P40 (aiserver, 2x Tesla P40): 4 PAW-ready {Li_sv,F,O,N,P,S,Ag} Wave 6 structures (Li2PO2N LiPON, LiPN2, LiP, Li2O2)!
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
    w6_man = json.loads((w5 / "wave6_inorganic_sei_manifest.json").read_text(encoding="utf-8"))["structures"]
    sc = Path(r"C:\Users\USTC\.gemini\antigravity\brain\65bfe6f4-64c6-41ba-9eb6-526c2d4de9c3\scratch")

    # 1. main_server Batches G, H (48 inorganic crystals) + Batch I (12 PAW-PBE elastic tensors)
    m_root = sc / "main_server_wave6_GHI"
    if m_root.exists():
        shutil.rmtree(m_root)
    m_root.mkdir(parents=True)

    cif_dirs = [w5 / "cifs_inorganic_wave6", w5 / "cifs_extended_170", w5 / "cifs", Path(r"d:\博士课题\SEI\discovery_68formulas_v4\cifs")]
    mid = len(w6_man) // 2
    build_main_batch("stageB_main_dec04_wave6_batchG_inorg1", "w6_main_G", w6_man[:mid], cif_dirs, 3, m_root, mode="first_pass")
    build_main_batch("stageB_main_dec04_wave6_batchH_inorg2", "w6_main_H", w6_man[mid:], cif_dirs, 2, m_root, mode="first_pass")

    elastic_batch2 = [
        {"formula": "Li2ZrN2", "label": "Li2ZrN2_mp3216", "cif_file": "Li2ZrN2_mp3216.cif"},
        {"formula": "Li6NI3", "label": "Li6NI3_mp675488", "cif_file": "Li6NI3_mp675488.cif"},
        {"formula": "LiSi2N3", "label": "LiSi2N3_mp5853", "cif_file": "LiSi2N3_mp5853.cif"},
        {"formula": "LiBeN", "label": "LiBeN_mp29463", "cif_file": "LiBeN_mp29463.cif"},
        {"formula": "LiSrN", "label": "LiSrN_mp29754", "cif_file": "LiSrN_mp29754.cif"},
        {"formula": "LiBaN", "label": "LiBaN_mp1247100", "cif_file": "LiBaN_mp1247100.cif"},
        {"formula": "BaF2", "label": "BaF2_mp1029", "cif_file": "BaF2_mp1029.cif"},
        {"formula": "LiBO2", "label": "LiBO2_mp14232", "cif_file": "LiBO2_mp14232.cif"},
        {"formula": "Li4B2O5", "label": "Li4B2O5_mp768890", "cif_file": "Li4B2O5_mp768890.cif"},
        {"formula": "Li2PO2N", "label": "Li2PO2N_mp1020019", "cif_file": "Li2PO2N_mp1020019.cif"},
        {"formula": "LiPN2", "label": "LiPN2_mp3524", "cif_file": "LiPN2_mp3524.cif"},
        {"formula": "LiAlO2", "label": "LiAlO2_mp8001", "cif_file": "LiAlO2_mp8001.cif"},
    ]
    build_main_batch("stageB_main_dec04_wave6_batchI_elastic2", "w6_main_I", elastic_batch2, cif_dirs, 2, m_root, mode="elastic")

    tar_main = sc / "main_server_wave6_GHI.tar.gz"
    with tarfile.open(tar_main, "w:gz") as tf:
        for b in ("stageB_main_dec04_wave6_batchG_inorg1", "stageB_main_dec04_wave6_batchH_inorg2", "stageB_main_dec04_wave6_batchI_elastic2"):
            tf.add(m_root / b, arcname=b)
    print("MAIN_W6_TAR:", tar_main)

    # 2. V100 3-GPU Wave 6 bundle (48 inorganic crystals)
    v100_man = [
        {
            "label": it["label"], "formula": it["formula"], "source": f"MP_OPTIMADE:{it['mp_id']}",
            "gpu_slot": f"V100-{i % 3}", "priority": "Wave6_Inorganic", "family": "solid_state_inorganic_sei",
            "nsites": it["nsites"], "cif_file": it["cif_file"], "configuration_type": "real_ordered_polymorph",
        }
        for i, it in enumerate(w6_man)
    ]
    v_zip = sc / "wave6_inorg_v100_bundle.zip"
    with zipfile.ZipFile(v_zip, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("wave5_structure_manifest.json", json.dumps({"total_structures": len(v100_man), "structures": v100_man}, indent=2))
        zf.write(w5 / "run_wave5_v100_3gpu_and_grand_potential.py", arcname="run_wave5_v100_3gpu_and_grand_potential.py")
        for it in w6_man:
            zf.write(w5 / "cifs_inorganic_wave6" / it["cif_file"], arcname=f"cifs/{it['cif_file']}")
    print("V100_W6_ZIP:", v_zip, "| structures:", len(v100_man))

    # 3. P40 Wave 6 PAW-ready batch (Li2PO2N LiPON, LiPN2, LiP, Li2O2)
    p40_items = [it for it in w6_man if it["p40_paw_ready"]]
    p40_tar = sc / "wave6_p40_lipon_batch3.tar.gz"
    p40_tmp = sc / "p40_w6_tmp"
    if p40_tmp.exists():
        shutil.rmtree(p40_tmp)
    (p40_tmp / "poscars").mkdir(parents=True)
    for it in p40_items:
        pos_b, _, _, _ = cif_to_poscar_and_kmesh(w5 / "cifs_inorganic_wave6" / it["cif_file"], it["label"])
        (p40_tmp / "poscars" / f"{it['label']}.POSCAR").write_bytes(pos_b)
    runner_txt = (w5 / "p40_vasp_staging" / "run_wave5_p40_vasp.py").read_text(encoding="utf-8").replace("wave5_p40_vasp_v3", "wave6_p40_lipon_batch3")
    (p40_tmp / "run_wave5_p40_vasp.py").write_bytes(runner_txt.replace("\r\n", "\n").encode("utf-8"))
    sbatch_txt = (w5 / "p40_vasp_staging" / "submit_wave5_p40.sbatch").read_text(encoding="utf-8").replace("wave5_p40_vasp_v3", "wave6_p40_lipon_batch3").replace("wave5_p40", "w6_p40_ln")
    (p40_tmp / "submit_wave5_p40.sbatch").write_bytes(sbatch_txt.replace("\r\n", "\n").encode("utf-8"))
    with tarfile.open(p40_tar, "w:gz") as tf:
        for f in [p40_tmp / "run_wave5_p40_vasp.py", p40_tmp / "submit_wave5_p40.sbatch"] + list((p40_tmp / "poscars").glob("*.POSCAR")):
            tf.add(f, arcname=str(f.relative_to(p40_tmp)))
    print("P40_W6_TAR:", p40_tar, "| PAW-ready:", [it["formula"] for it in p40_items])


if __name__ == "__main__":
    main()
