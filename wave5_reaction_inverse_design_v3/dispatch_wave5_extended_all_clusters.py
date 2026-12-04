"""
Builds and packages the next massive Wave 5 extended batches across ALL THREE clusters:
  1. `main_server` (RTX 4090s, certified ENCUT=650 eV OpenACC GPU-VASP):
     - Batch D (`w5_main_D_ext1`, 3-GPU Slurm array): first half of newly fetched extended 170-formula CIFs (nsites <= 36)
     - Batch E (`w5_main_E_ext2`, 2-GPU Slurm array): second half of newly fetched extended 170-formula CIFs
     - Batch F (`w5_main_F_el`,   2-GPU Slurm array): PAW-PBE relaxed-ion 6x6 elastic tensor (IBRION=6, NFREE=2, ISIF=3)
       on our top 12 Wave 5 P0/P1 single-phase champions (Li4NCl, Li5NCl2, Li6NCl3, Li5NBr2, Li9S3N, Li3AlN2, LiMgN,
       LiCaN, Li4SSe, SrF2, LaF3, CsF)!
  2. `V100` (`veeke002`, 3x Tesla V100-SXM2-16GB):
     - `wave5_ext_v100_bundle.zip`: Full SevenNet-0 relaxation + 6x6 Cij + HNF + CI-NEB across all newly fetched
       extended Wave 5 structures sharded across V100-0, V100-1, V100-2!
  3. `P40` (`aiserver`, 2x Tesla P40):
     - `wave5_p40_ext_batch2.tar.gz`: Clean LF-normalized POSCARs for all newly fetched PAW-ready {Li_sv,F,O,N,P,S,Ag}
       extended structures (`Li2S2, LiNO2, LiNO3, LiSO3F, LiPO3, ...`)!
"""
from __future__ import annotations

import hashlib
import json
import shutil
import tarfile
import zipfile
from pathlib import Path

from stage_main_server_wave5_batches import cif_to_poscar_and_kmesh


MAIN_RUN_PY_EXT = '''"""Wave 5 Extended main-cluster GPU-VASP driver (certified VASP_GPU_approved.json + potpaw_PBE.54)."""
from hashlib import sha256
import json, math, os, re, shutil, subprocess, sys, tarfile
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent
RUNTIME = Path.home() / "sei_inverse_design/runtime"
GPU = os.environ["CUDA_VISIBLE_DEVICES"]
JOB = os.environ["SLURM_JOB_ID"]
APPROVAL = json.loads((RUNTIME / "VASP_GPU_approved.json").read_bytes())
BINARY = Path(APPROVAL["binary"])
BINARY_SHA = "78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698"
PAW_ARCHIVE = Path("/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz")
PAW_ARCHIVE_SHA = "242545abdd60647b8dc49d724da0cb8ef3f2068987b5963f0433c995c8dfd5e9"
if not GPU or "," in GPU or not APPROVAL["accepted"] or sha256(BINARY.read_bytes()).hexdigest() != BINARY_SHA:
    raise RuntimeError("Approved GPU VASP binary required")
if sha256(PAW_ARCHIVE.read_bytes()).hexdigest() != PAW_ARCHIVE_SHA:
    raise RuntimeError("PAW archive SHA mismatch")
BUILD = APPROVAL["build"]
MPI_ROOT = Path(BUILD["MPI_root"])
LAUNCH = [str(MPI_ROOT / "bin/mpirun"), *BUILD["MPI_launcher_arguments"], str(BINARY)]
ENV = dict(os.environ, LD_LIBRARY_PATH=BUILD["runtime_library_path"],
           PATH=str(MPI_ROOT / "bin") + ":" + os.environ["PATH"], OPAL_PREFIX=str(MPI_ROOT),
           CUDA_VISIBLE_DEVICES=GPU, OMP_NUM_THREADS="2", MKL_NUM_THREADS="1",
           MKL_THREADING_LAYER="SEQUENTIAL", NVCOMPILER_ACC_TIME="0")

PAW_PREF = {
    "Li": "Li_sv", "Ca": "Ca_sv", "Sr": "Sr_sv", "Ba": "Ba_sv", "Cs": "Cs_sv", "Y": "Y_sv",
    "Zr": "Zr_sv", "Sc": "Sc_sv", "Ti": "Ti_sv", "Rb": "Rb_sv", "K": "K_sv",
    "Bi": "Bi_d", "In": "In_d", "Sn": "Sn_d", "Ga": "Ga_d", "Ge": "Ge_d",
}
rows_in = json.loads((ROOT / "inputs.json").read_bytes())
ELASTIC_MODE = any(r.get("mode") == "elastic" for r in rows_in)

needed_syms = set()
for entry in rows_in:
    for symbol in (ROOT / entry["case"] / "POSCAR").read_text(encoding="utf-8").splitlines()[5].split():
        needed_syms.add(symbol)

PAWS = {}
avail_map = {}
with tarfile.open(PAW_ARCHIVE, "r:gz") as archive:
    for item in archive:
        parts = Path(item.name).parts
        if item.isfile() and len(parts) == 2 and parts[1] == "POTCAR":
            avail_map[parts[0]] = item
    PAW_KEYS = {}
    for sym in needed_syms:
        pref = PAW_PREF.get(sym, sym)
        if pref in avail_map:
            PAW_KEYS[sym] = pref
        elif sym in avail_map:
            PAW_KEYS[sym] = sym
        else:
            raise RuntimeError(f"No PAW found for {sym}")
    for key in set(PAW_KEYS.values()):
        PAWS[key] = archive.extractfile(avail_map[key]).read()

VALENCE = {symbol: int(float(re.search(rb"ZVAL\\s*=\\s*([0-9.]+)", PAWS[key]).group(1)))
           for symbol, key in PAW_KEYS.items()}
WORK = ROOT / f"job_{JOB}"
WORK.mkdir(exist_ok=True)
shutil.copyfile(__file__, WORK / "executed_driver.py")


def calculation(folder, poscar, paw, mesh, mode, spin, counts, symbols):
    folder.mkdir(exist_ok=True)
    (folder / "POSCAR").write_bytes(poscar)
    (folder / "POTCAR").write_bytes(paw)
    spin_lines = f"ISPIN = {spin}\\n"
    if spin == 2:
        spin_lines += "MAGMOM = " + " ".join(f"{n}*{0.0 if s == 'Li' else 0.5}" for n, s in zip(counts, symbols)) + "\\n"
    if mode == "relax":
        tail = "IBRION = 2\\nISIF = 3\\nNSW = 65\\nEDIFFG = -0.02\\n"
    elif mode == "elastic":
        tail = "IBRION = 6\\nISIF = 3\\nNFREE = 2\\nPOTIM = 0.015\\nNSW = 1\\n"
    else:
        tail = "IBRION = -1\\nISIF = 2\\nNSW = 0\\nLORBIT = 11\\nNEDOS = 801\\n"
    (folder / "INCAR").write_text(
        "SYSTEM = SEI Wave5 Ext GPU PBE\\nPREC = Accurate\\nENCUT = 650\\nEDIFF = 1E-7\\nNELM = 160\\n"
        "GGA = PE\\nISYM = 0\\nISMEAR = 0\\nSIGMA = 0.05\\nLREAL = .FALSE.\\nADDGRID = .TRUE.\\n"
        "LASPH = .TRUE.\\nLWAVE = .FALSE.\\nLCHARG = .FALSE.\\n" + spin_lines + tail
    )
    (folder / "KPOINTS").write_text("Gamma\\n0\\nGamma\\n" + " ".join(map(str, mesh)) + "\\n0 0 0\\n")
    try:
        with (folder / "vasp.stdout").open("w") as stream:
            subprocess.run(LAUNCH, cwd=folder, env=ENV, stdout=stream, stderr=subprocess.STDOUT, check=True)
    finally:
        (folder / "POTCAR").unlink(missing_ok=True)
    outcar_txt = (folder / "OUTCAR").read_text(errors="replace")
    if ("OpenACC runtime initialized" not in (folder / "vasp.stdout").read_text(errors="replace")
            or "General timing and accounting" not in outcar_txt):
        raise ValueError("OpenACC proof or normal VASP termination missing")
    xml = (folder / "vasprun.xml").read_bytes()
    tree = ET.fromstring(xml)
    steps = tree.findall("calculation")
    last = steps[-1]
    force = [math.sqrt(sum(float(y) ** 2 for y in x.text.split())) for x in last.findall("varray[@name='forces']/v")]
    stress = [abs(float(y) * 0.1) for x in last.findall("varray[@name='stress']/v") for y in x.text.split()]
    energy = float(last.findtext("energy/i[@name='e_0_energy']"))
    out = dict(energy_eV=energy, force_eV_A=max(force), stress_GPa=max(stress),
               XML_sha256=sha256(xml).hexdigest(), ionic_steps=len(steps))
    if mode == "elastic":
        # Parse TOTAL ELASTIC MODULI (kBar) from OUTCAR -> GPa
        m = re.search(r"TOTAL ELASTIC MODULI \\(kBar\\).*?\\n\\s*Direction.*?\\n\\s*-+\\n((?:\\s*X[XYZ].*\\n|\\s*Y[YZ].*\\n|\\s*Z[XZ].*\\n){6})", outcar_txt)
        if m:
            mat = [[round(float(v) * 0.1, 3) for v in ln.split()[1:7]] for ln in m.group(1).strip().splitlines()]
            out["Cij_GPa"] = mat
    return out


def run(entry):
    raw = (ROOT / entry["case"] / "POSCAR").read_bytes()
    lines = raw.decode().splitlines()
    symbols = lines[5].split()
    counts = list(map(int, lines[6].split()))
    paw = b"".join(PAWS[PAW_KEYS[symbol]] for symbol in symbols)
    electrons = sum(n * VALENCE[s] for n, s in zip(counts, symbols))
    spin = 1 + electrons % 2
    target = WORK / entry["case"]
    target.mkdir(exist_ok=True)
    evidence = dict(entry=entry, binary_sha256=BINARY_SHA, paw_sha256=sha256(paw).hexdigest(),
                    gpu=GPU, job=JOB, spin=spin, neutral_electrons=electrons,
                    model_scope="PBE elastic" if entry.get("mode") == "elastic" else "PBE first-pass")
    try:
        mesh = entry["kmesh"]
        evidence["relax"] = calculation(target / "relax", raw, paw, mesh, "relax", spin, counts, symbols)
        relaxed = (target / "relax" / "CONTCAR").read_bytes()
        if entry.get("mode") == "elastic":
            evidence["elastic"] = calculation(target / "elastic", relaxed, paw, mesh, "elastic", spin, counts, symbols)
        else:
            if evidence["relax"]["force_eV_A"] > 0.025 or evidence["relax"]["stress_GPa"] > 0.6:
                raise ValueError("Parent relaxation outside first-pass gate")
            evidence["electronic"] = calculation(target / "electronic", relaxed, paw,
                                                 [math.ceil(k * 1.2) for k in mesh], "static", spin, counts, symbols)
    except Exception as exc:
        evidence["requires_review"] = str(exc)
    return evidence


slot = int(sys.argv[1])
stride = int(sys.argv[2]) if len(sys.argv) > 2 else 1
rows = []
for i, entry in enumerate(rows_in):
    if i % stride != slot:
        continue
    print(f"start {entry['case']} {entry['formula']} ({entry['label']}) {entry['atoms']} atoms; Slurm GPU {GPU}", flush=True)
    rows.append(run(entry))
    p = WORK / f"results_lane{slot}.tmp"
    p.write_text(json.dumps(rows, indent=2, allow_nan=False) + "\\n")
    p.replace(WORK / f"results_lane{slot}.json")
    print(f"closed {entry['case']} — {'review: ' + rows[-1]['requires_review'] if 'requires_review' in rows[-1] else 'OK'}", flush=True)
'''


def build_main_batch(batch_name: str, job_name: str, items: list[dict], cif_dirs: list[Path], array_lanes: int, out_root: Path, mode: str = "first_pass"):
    bdir = out_root / batch_name
    bdir.mkdir(parents=True, exist_ok=True)
    inputs = []
    for idx, it in enumerate(items):
        cpath = None
        for d in cif_dirs:
            p = d / it["cif_file"]
            if p.exists():
                cpath = p
                break
        if cpath is None:
            continue
        pos_bytes, nat, els, kmesh = cif_to_poscar_and_kmesh(cpath, it["label"])
        cid = f"case_{idx:03d}"
        (bdir / cid).mkdir(exist_ok=True)
        (bdir / cid / "POSCAR").write_bytes(pos_bytes)
        inputs.append({
            "case": cid,
            "formula": it["formula"],
            "label": it["label"],
            "atoms": nat,
            "elements": els,
            "kmesh": kmesh,
            "mode": mode,
            "poscar_sha256": hashlib.sha256(pos_bytes).hexdigest(),
        })
    (bdir / "inputs.json").write_bytes((json.dumps(inputs, indent=2) + "\n").encode("utf-8"))
    (bdir / "run.py").write_bytes(MAIN_RUN_PY_EXT.encode("utf-8"))
    sbatch = (
        f"#!/bin/bash\n"
        f"#SBATCH --job-name={job_name}\n"
        f"#SBATCH --partition=gpu\n"
        f"#SBATCH --gres=gpu:1\n"
        f"#SBATCH --array=0-{array_lanes - 1}\n"
        f"#SBATCH --cpus-per-task=2\n"
        f"#SBATCH --mem=12G\n"
        f"#SBATCH --time=2-00:00:00\n"
        f"#SBATCH --output=slurm_%A_%a.out\n"
        f"set -euo pipefail\n"
        f"echo \"Node $(hostname), CUDA_VISIBLE_DEVICES=${{CUDA_VISIBLE_DEVICES:-unset}}, Lane ${{SLURM_ARRAY_TASK_ID}}/{array_lanes}\"\n"
        f"nvidia-smi --query-gpu=index,name,uuid,memory.total --format=csv,noheader\n"
        f"exec /public/software/anaconda3/bin/python3 -u run.py \"${{SLURM_ARRAY_TASK_ID}}\" {array_lanes}\n"
    )
    (bdir / "run.sbatch").write_bytes(sbatch.encode("utf-8"))
    print(f"[MAIN] {batch_name}: {len(inputs)} structures, lanes={array_lanes}, mode={mode}")


def main():
    w5 = Path(r"d:\博士课题\SEI\wave5_reaction_inverse_design_v3")
    ext_man = json.loads((w5 / "wave5_extended_170_manifest.json").read_text(encoding="utf-8"))["structures"]
    sc = Path(r"C:\Users\USTC\.gemini\antigravity\brain\65bfe6f4-64c6-41ba-9eb6-526c2d4de9c3\scratch")

    # 1. Main server Batches D, E (extended 170-formula space) + F (full PAW-PBE 6x6 elastic on top 12 P0/P1 champions!)
    m_root = sc / "main_server_wave5_DEF"
    if m_root.exists():
        shutil.rmtree(m_root)
    m_root.mkdir(parents=True)

    mid = len(ext_man) // 2
    cif_dirs = [w5 / "cifs_extended_170", w5 / "cifs", Path(r"d:\博士课题\SEI\discovery_68formulas_v4\cifs")]
    build_main_batch("stageB_main_dec04_wave5_batchD_ext1", "w5_main_D", ext_man[:mid], cif_dirs, 3, m_root, mode="first_pass")
    build_main_batch("stageB_main_dec04_wave5_batchE_ext2", "w5_main_E", ext_man[mid:], cif_dirs, 2, m_root, mode="first_pass")

    elastic_champions = [
        {"formula": "Li4NCl", "label": "Li4NCl_mp29149_R3m", "cif_file": "Li4NCl_mp29149_R3m.cif"},
        {"formula": "Li5NCl2", "label": "Li5NCl2_mp29151_R3m", "cif_file": "Li5NCl2_mp29151_R3m.cif"},
        {"formula": "Li6NCl3", "label": "Li6NCl3_mp34038", "cif_file": "Li6NCl3_mp34038.cif"},
        {"formula": "Li5NBr2", "label": "Li5NBr2_mp29025", "cif_file": "Li5NBr2_mp29025.cif"},
        {"formula": "Li9S3N", "label": "Li9S3N_mp557964_Pm3m", "cif_file": "Li9S3N_mp557964_Pm3m.cif"},
        {"formula": "Li3AlN2", "label": "Li3AlN2_Ia3", "cif_file": "Li3AlN2_mp-28545_12atoms.cif"},
        {"formula": "LiMgN", "label": "LiMgN_F43m", "cif_file": "LiMgN_mp-36148_3atoms.cif"},
        {"formula": "LiCaN", "label": "LiCaN_mp31468_Pnma", "cif_file": "LiCaN_mp31468_Pnma.cif"},
        {"formula": "Li4SSe", "label": "Li4SSe_AF_solid_solution", "cif_file": "Li4SSe_AF_solid_solution.cif"},
        {"formula": "SrF2", "label": "SrF2_Fm3m", "cif_file": "SrF2_mp-981_3atoms.cif"},
        {"formula": "LaF3", "label": "LaF3_tysonite", "cif_file": "LaF3_mp-905_8atoms.cif"},
        {"formula": "CsF", "label": "CsF_mp1784_Fm3m_ground", "cif_file": "CsF_mp1784_Fm3m_ground.cif"},
    ]
    # Auto-resolve exact V4 filenames if mp-id differs
    for ec in elastic_champions:
        if not any((d / ec["cif_file"]).exists() for d in cif_dirs):
            hits = list((Path(r"d:\博士课题\SEI\discovery_68formulas_v4\cifs")).glob(f"{ec['formula']}_*.cif"))
            if hits:
                ec["cif_file"] = hits[0].name
    build_main_batch("stageB_main_dec04_wave5_batchF_elastic", "w5_main_F", elastic_champions, cif_dirs, 2, m_root, mode="elastic")

    tar_main = sc / "main_server_wave5_DEF.tar.gz"
    with tarfile.open(tar_main, "w:gz") as tf:
        for b in ("stageB_main_dec04_wave5_batchD_ext1", "stageB_main_dec04_wave5_batchE_ext2", "stageB_main_dec04_wave5_batchF_elastic"):
            tf.add(m_root / b, arcname=b)
    print("MAIN_TAR:", tar_main)

    # 2. V100 3-GPU extended SevenNet-0 bundle (all newly fetched extended structures sharded evenly across V100-0/1/2)
    v100_man = []
    for i, it in enumerate(ext_man):
        v100_man.append({
            "label": it["label"],
            "formula": it["formula"],
            "source": f"MP_OPTIMADE:{it['mp_id']}",
            "gpu_slot": f"V100-{i % 3}",
            "priority": "Wave5_Extended",
            "family": "extended_170_tractable",
            "nsites": it["nsites"],
            "cif_file": it["cif_file"],
            "configuration_type": "real_ordered_polymorph",
        })
    v_zip = sc / "wave5_ext_v100_bundle.zip"
    with zipfile.ZipFile(v_zip, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("wave5_structure_manifest.json", json.dumps({"total_structures": len(v100_man), "structures": v100_man}, indent=2))
        zf.write(w5 / "run_wave5_v100_3gpu_and_grand_potential.py", arcname="run_wave5_v100_3gpu_and_grand_potential.py")
        for it in ext_man:
            zf.write(w5 / "cifs_extended_170" / it["cif_file"], arcname=f"cifs/{it['cif_file']}")
    print("V100_ZIP:", v_zip, "| structures:", len(v100_man))

    # 3. P40 PAW-ready extended batch (strict UNIX LF POSCARs!)
    p40_items = [it for it in ext_man if it["p40_paw_ready"]]
    p40_tar = sc / "wave5_p40_ext_batch2.tar.gz"
    p40_tmp = sc / "p40_ext2_tmp"
    if p40_tmp.exists():
        shutil.rmtree(p40_tmp)
    (p40_tmp / "poscars").mkdir(parents=True)
    for it in p40_items:
        pos_b, _, _, _ = cif_to_poscar_and_kmesh(w5 / "cifs_extended_170" / it["cif_file"], it["label"])
        (p40_tmp / "poscars" / f"{it['label']}.POSCAR").write_bytes(pos_b)
    # Reuse wave5_p40 runner with updated BASE dir
    runner_txt = (w5 / "p40_vasp_staging" / "run_wave5_p40_vasp.py").read_text(encoding="utf-8").replace("wave5_p40_vasp_v3", "wave5_p40_ext_batch2")
    (p40_tmp / "run_wave5_p40_vasp.py").write_bytes(runner_txt.replace("\r\n", "\n").encode("utf-8"))
    sbatch_txt = (w5 / "p40_vasp_staging" / "submit_wave5_p40.sbatch").read_text(encoding="utf-8").replace("wave5_p40_vasp_v3", "wave5_p40_ext_batch2").replace("wave5_p40", "w5_p40_e2")
    (p40_tmp / "submit_wave5_p40.sbatch").write_bytes(sbatch_txt.replace("\r\n", "\n").encode("utf-8"))
    with tarfile.open(p40_tar, "w:gz") as tf:
        for f in [p40_tmp / "run_wave5_p40_vasp.py", p40_tmp / "submit_wave5_p40.sbatch"] + list((p40_tmp / "poscars").glob("*.POSCAR")):
            tf.add(f, arcname=str(f.relative_to(p40_tmp)))
    print("P40_TAR:", p40_tar, "| PAW-ready structures:", [it["formula"] for it in p40_items])


if __name__ == "__main__":
    main()
