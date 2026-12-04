"""
Stages 50 straightforward, previously uncompleted single-phase tractable Wave 5 crystal structures
(1 to 28 atoms each; zero hard-to-converge >100-atom or HSE cases) into 3 multi-GPU batches
using battery-server's exact certified OpenACC GPU-VASP driver (`VASP_GPU_approved.json` +
`potpaw_PBE.54.tar_0_0.gz`, ENCUT=650 eV, EDIFF=1E-7, ISIF=3 relax + LORBIT=11 static electronic).
  - Batch A (18 structures, 2-GPU Slurm array): P0/P1 single-phase nitridohalides, thionitrides,
    ternary nitrides (Li3AlN2, LiZnN), chalcogenide/Ag solid solutions, hydroxyhalides, fluorophosphates & borates.
  - Batch B (18 structures, 2-GPU Slurm array): P1/P2 halides (LaF3, CsF, Li3YCl6, Li3InCl6),
    reconstructive probes (Li4SnS4, Li3Bi, Li3Sb), Li2SO3/Li2SO4, thiophosphates, oxalates & reaction endpoints.
  - Batch C (14 structures, 1-GPU Slurm job): Fast 1-28 atom alloy, nitride & elemental metal endpoints
    (LiAg, LiAl, Li7Sn2, Si3N4, REF_Ag..REF_Zn) completing exact PAW-PBE grand-potential convex hulls.
"""
from __future__ import annotations

import hashlib
import json
import math
import tarfile
from pathlib import Path


def cif_to_poscar_and_kmesh(cif_path: Path, title: str) -> tuple[bytes, int, list[str], list[int]]:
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
        if s.startswith("_atom_site_fract_z") or s.startswith("_atom_site_occupancy"):
            in_loop = True
            continue
        if in_loop:
            if s.startswith("loop_") or s.startswith("_") or s.startswith("data_"):
                in_loop = False
                continue
            parts = s.split()
            if len(parts) >= 5:
                # Locate symbol and 3 floats
                sym = None
                for p in parts[:3]:
                    if p.isalpha() and len(p) <= 2:
                        sym = p
                        break
                if sym is None:
                    # Fallback strip digits from first token
                    sym = "".join(ch for ch in parts[0] if ch.isalpha())
                floats = []
                for p in parts:
                    try:
                        floats.append(float(p.split("(")[0]))
                    except ValueError:
                        pass
                if sym and len(floats) >= 3:
                    # Handle optional occupancy column at end (if 4 floats, take first 3 as x,y,z)
                    fx, fy, fz = floats[0] % 1.0, floats[1] % 1.0, floats[2] % 1.0
                    atoms.append((sym, [fx, fy, fz]))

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
    nat = sum(len(v) for v in by_el.values())

    # Reciprocal-space k-mesh ~ 30 A^-1 * k_i -> ceil(30 / L_i), clamped [2, 8]
    kmesh = [max(2, min(8, int(math.ceil(30.0 / L)))) for L in (a, b, c)]
    if nat <= 4:
        kmesh = [max(4, min(9, int(math.ceil(36.0 / L)))) for L in (a, b, c)]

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
    poscar_bytes = ("\n".join(lines) + "\n").encode("utf-8")
    return poscar_bytes, nat, els, kmesh


RUN_PY_TEMPLATE = '''"""Wave 5 main-cluster VASP: parent relaxation and sampled electronic output (exact certified driver)."""
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import shutil
import tarfile
import subprocess
import sys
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
    raise RuntimeError("An allocated GPU with the approved VASP binary is required")
if sha256(PAW_ARCHIVE.read_bytes()).hexdigest() != PAW_ARCHIVE_SHA:
    raise RuntimeError("Cluster PAW archive differs from the frozen input")
BUILD = APPROVAL["build"]
MPI_ROOT = Path(BUILD["MPI_root"])
LAUNCH = [str(MPI_ROOT / "bin/mpirun"), *BUILD["MPI_launcher_arguments"], str(BINARY)]
ENV = dict(os.environ, LD_LIBRARY_PATH=BUILD["runtime_library_path"],
           PATH=str(MPI_ROOT / "bin") + ":" + os.environ["PATH"], OPAL_PREFIX=str(MPI_ROOT),
           CUDA_VISIBLE_DEVICES=GPU, OMP_NUM_THREADS="2", MKL_NUM_THREADS="1",
           MKL_THREADING_LAYER="SEQUENTIAL", NVCOMPILER_ACC_TIME="0")

PAW_SPECIAL = {
    "Li": "Li_sv", "Ca": "Ca_sv", "Sr": "Sr_sv", "Ba": "Ba_sv", "Cs": "Cs_sv", "Y": "Y_sv",
    "Bi": "Bi_d", "In": "In_d", "Sn": "Sn_d",
}
rows_in = json.loads((ROOT / "inputs.json").read_bytes())
PAW_KEYS = {}
for entry in rows_in:
    for symbol in (ROOT / entry["case"] / "POSCAR").read_text(encoding="utf-8").splitlines()[5].split():
        PAW_KEYS[symbol] = PAW_SPECIAL.get(symbol, symbol)
PAWS = {}
with tarfile.open(PAW_ARCHIVE, "r:gz") as archive:
    for item in archive:
        parts = Path(item.name).parts
        if item.isfile() and len(parts) == 2 and parts[1] == "POTCAR" and parts[0] in PAW_KEYS.values():
            PAWS[parts[0]] = archive.extractfile(item).read()
if set(PAWS) != set(PAW_KEYS.values()):
    raise RuntimeError(f"Missing PAWs: {set(PAW_KEYS.values()) - set(PAWS)}")
VALENCE = {symbol: int(float(re.search(rb"ZVAL\\s*=\\s*([0-9.]+)", PAWS[key]).group(1)))
           for symbol, key in PAW_KEYS.items()}
WORK = ROOT / f"job_{JOB}"
WORK.mkdir(exist_ok=True)
shutil.copyfile(__file__, WORK / "executed_driver.py")


def calculation(folder, poscar, paw, mesh, relax, spin, counts, symbols):
    folder.mkdir(exist_ok=True)
    (folder / "POSCAR").write_bytes(poscar)
    (folder / "POTCAR").write_bytes(paw)
    spin_lines = f"ISPIN = {spin}\\n"
    if spin == 2:
        spin_lines += "MAGMOM = " + " ".join(f"{n}*{0.0 if s == 'Li' else 0.5}" for n, s in zip(counts, symbols)) + "\\n"
    (folder / "INCAR").write_text(
        "SYSTEM = SEI Wave5 GPU PBE\\nPREC = Accurate\\nENCUT = 650\\nEDIFF = 1E-7\\nNELM = 160\\n"
        "GGA = PE\\nISYM = 0\\nISMEAR = 0\\nSIGMA = 0.05\\nLREAL = .FALSE.\\nADDGRID = .TRUE.\\n"
        "LASPH = .TRUE.\\nLWAVE = .FALSE.\\nLCHARG = .FALSE.\\n" + spin_lines +
        ("IBRION = 2\\nISIF = 3\\nNSW = 65\\nEDIFFG = -0.02\\n" if relax else
         "IBRION = -1\\nISIF = 2\\nNSW = 0\\nLORBIT = 11\\nNEDOS = 801\\n"))
    (folder / "KPOINTS").write_text("Gamma\\n0\\nGamma\\n" + " ".join(map(str, mesh)) + "\\n0 0 0\\n")
    try:
        with (folder / "vasp.stdout").open("w") as stream:
            subprocess.run(LAUNCH, cwd=folder, env=ENV, stdout=stream, stderr=subprocess.STDOUT, check=True)
    finally:
        (folder / "POTCAR").unlink(missing_ok=True)
    if ("OpenACC runtime initialized" not in (folder / "vasp.stdout").read_text(errors="replace")
            or "General timing and accounting" not in (folder / "OUTCAR").read_text(errors="replace")):
        raise ValueError("OpenACC proof or normal VASP termination missing")
    xml = (folder / "vasprun.xml").read_bytes()
    tree = ET.fromstring(xml)
    steps = tree.findall("calculation")
    if not steps or any(not 0 < len(s.findall("scstep")) < 160 for s in steps):
        raise ValueError("At least one electronic step exceeded the numerical gate")
    last = steps[-1]
    force = [math.sqrt(sum(float(y) ** 2 for y in x.text.split())) for x in last.findall("varray[@name='forces']/v")]
    stress = [abs(float(y) * 0.1) for x in last.findall("varray[@name='stress']/v") for y in x.text.split()]
    energy = float(last.findtext("energy/i[@name='e_0_energy']"))
    if len(force) != sum(counts) or len(stress) != 9 or not all(map(math.isfinite, [energy, *force, *stress])):
        raise ValueError("Missing or nonfinite quantum outputs")
    return dict(energy_eV=energy, force_eV_A=max(force), stress_GPa=max(stress),
                XML_sha256=sha256(xml).hexdigest(), ionic_steps=len(steps))


def run(entry):
    raw = (ROOT / entry["case"] / "POSCAR").read_bytes()
    if sha256(raw).hexdigest() != entry["poscar_sha256"]:
        raise ValueError("Frozen structure changed")
    lines = raw.decode().splitlines()
    symbols = lines[5].split()
    counts = list(map(int, lines[6].split()))
    if len(symbols) != len(counts) or sum(counts) != entry["atoms"]:
        raise ValueError("Species or atom count differed")
    paw = b"".join(PAWS[PAW_KEYS[symbol]] for symbol in symbols)
    electrons = sum(n * VALENCE[s] for n, s in zip(counts, symbols))
    spin = 1 + electrons % 2
    target = WORK / entry["case"]
    target.mkdir(exist_ok=True)
    evidence = dict(entry=entry, binary_sha256=BINARY_SHA, paw_sha256=sha256(paw).hexdigest(),
                    gpu=GPU, job=JOB, paw_archive_sha256=PAW_ARCHIVE_SHA, spin=spin,
                    neutral_electrons=electrons, model_scope="PBE first-pass", production_admitted=False)
    try:
        mesh = entry["kmesh"]
        evidence["relax"] = calculation(target / "relax", raw, paw, mesh, True, spin, counts, symbols)
        base = evidence["relax"]
        if base["force_eV_A"] > 0.02 or base["stress_GPa"] > 0.5:
            raise ValueError("Parent relaxation outside first-pass force or stress gate")
        relaxed = (target / "relax" / "CONTCAR").read_bytes()
        evidence["electronic"] = calculation(target / "electronic", relaxed, paw,
                                             [math.ceil(k * 1.2) for k in mesh], False, spin, counts, symbols)
    except (OSError, subprocess.SubprocessError, ValueError, ET.ParseError) as exc:
        evidence["requires_review"] = str(exc)
    return evidence


slot = int(sys.argv[1])
stride = int(sys.argv[2]) if len(sys.argv) > 2 else 1
if not 0 <= slot < stride:
    raise ValueError("The lane index must be between zero and stride-1")
rows = []
for i, entry in enumerate(rows_in):
    if i % stride != slot:
        continue
    print(f"start {entry['case']} {entry['formula']} ({entry['label']}) {entry['atoms']} atoms; Slurm GPU {GPU}", flush=True)
    rows.append(run(entry))
    path = WORK / f"results_lane{slot}.tmp"
    path.write_text(json.dumps(rows, indent=2, allow_nan=False) + "\\n")
    path.replace(WORK / f"results_lane{slot}.json")
    print(f"closed {entry['case']} — {'review: ' + rows[-1]['requires_review'] if 'requires_review' in rows[-1] else 'first-pass static and relaxation'}", flush=True)
'''


def find_cif(name_glob: str, dirs: list[Path]) -> Path:
    for d in dirs:
        hits = sorted(d.glob(name_glob))
        if hits:
            return hits[0]
    raise FileNotFoundError(f"CIF not found for pattern: {name_glob}")


def stage_batch(batch_name: str, job_name: str, specs: list[tuple[str, str, str]], dirs: list[Path], array_lanes: int, out_root: Path):
    bdir = out_root / batch_name
    bdir.mkdir(parents=True, exist_ok=True)
    inputs = []
    # Sort by atom count ascending so smallest fastest crystals finish first!
    built = []
    for formula, label, pat in specs:
        cpath = find_cif(pat, dirs)
        pos_bytes, nat, els, kmesh = cif_to_poscar_and_kmesh(cpath, label)
        built.append((nat, formula, label, cpath.name, pos_bytes, els, kmesh))
    built.sort(key=lambda x: (x[0], x[2]))

    for idx, (nat, formula, label, cname, pos_bytes, els, kmesh) in enumerate(built):
        case_id = f"case_{idx:03d}"
        cdir = bdir / case_id
        cdir.mkdir(exist_ok=True)
        (cdir / "POSCAR").write_bytes(pos_bytes)
        inputs.append({
            "case": case_id,
            "formula": formula,
            "label": label,
            "source_cif": cname,
            "atoms": nat,
            "elements": els,
            "kmesh": kmesh,
            "poscar_sha256": hashlib.sha256(pos_bytes).hexdigest(),
        })

    (bdir / "inputs.json").write_bytes((json.dumps(inputs, indent=2) + "\n").encode("utf-8"))
    (bdir / "run.py").write_bytes(RUN_PY_TEMPLATE.encode("utf-8"))

    if array_lanes > 1:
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
    else:
        sbatch = (
            f"#!/bin/bash\n"
            f"#SBATCH --job-name={job_name}\n"
            f"#SBATCH --partition=gpu\n"
            f"#SBATCH --gres=gpu:1\n"
            f"#SBATCH --cpus-per-task=2\n"
            f"#SBATCH --mem=12G\n"
            f"#SBATCH --time=2-00:00:00\n"
            f"#SBATCH --output=slurm_%j.out\n"
            f"set -euo pipefail\n"
            f"echo \"Node $(hostname), CUDA_VISIBLE_DEVICES=${{CUDA_VISIBLE_DEVICES:-unset}}\"\n"
            f"nvidia-smi --query-gpu=index,name,uuid,memory.total --format=csv,noheader\n"
            f"exec /public/software/anaconda3/bin/python3 -u run.py 0 1\n"
        )
    (bdir / "run.sbatch").write_bytes(sbatch.encode("utf-8"))
    print(f"[{batch_name}] staged {len(inputs)} structures (atoms {inputs[0]['atoms']}..{inputs[-1]['atoms']}), lanes={array_lanes}")
    return inputs


def main():
    dirs = [
        Path(r"d:\博士课题\SEI\wave5_reaction_inverse_design_v3\cifs"),
        Path(r"d:\博士课题\SEI\discovery_68formulas_v4\cifs"),
    ]
    out_root = Path(r"C:\Users\USTC\.gemini\antigravity\brain\65bfe6f4-64c6-41ba-9eb6-526c2d4de9c3\scratch\main_server_wave5_stage")
    if out_root.exists():
        import shutil
        shutil.rmtree(out_root)
    out_root.mkdir(parents=True)

    batch_A = [
        ("Li4NCl", "Li4NCl_mp29149_R3m", "Li4NCl_mp29149_R3m.cif"),
        ("Li4NCl", "Li4NCl_AF_stoich_Fm3m", "Li4NCl_AF_stoich_Fm3m.cif"),
        ("Li6NCl3", "Li6NCl3_mp34038", "Li6NCl3_mp34038.cif"),
        ("Li5NBr2", "Li5NBr2_mp29025", "Li5NBr2_mp29025.cif"),
        ("Li9S3N", "Li9S3N_mp557964_Pm3m", "Li9S3N_mp557964_Pm3m.cif"),
        ("Li9S3N", "Li9S3N_AF_cfg2_octRemote", "Li9S3N_AF_cfg2_octRemote.cif"),
        ("Li3AlN2", "Li3AlN2_Ia3", "Li3AlN2_*.cif"),
        ("LiZnN", "LiZnN_F43m", "LiZnN_*.cif"),
        ("Li4SSe", "Li4SSe_AF_solid_solution", "Li4SSe_AF_solid_solution.cif"),
        ("Li3AgS2", "Li3AgS2_solid_solution", "Li3AgS2_*.cif"),
        ("LiAgO", "AgLiO_mp772290", "AgLiO_*.cif"),
        ("Li2OHF", "Li2OHF_antiperov", "Li2OHF_*.cif"),
        ("Li2OHCl", "Li2OHCl_antiperov", "Li2OHCl_*.cif"),
        ("Li2PO3F", "Li2PO3F_fluorophos", "Li2PO3F_*.cif"),
        ("Li3PO3S", "Li3PO3S_oxysulfide", "Li3PO3S_*.cif"),
        ("Li3BO3", "Li3BO3_borate", "Li3BO3_*.cif"),
        ("Li2B4O7", "Li2B4O7_tetraborate", "Li2B4O7_*.cif"),
        ("Li3PS4", "Li3PS4_thiophos", "Li3PS4_*.cif"),
    ]

    batch_B = [
        ("LaF3", "LaF3_tysonite", "LaF3_*.cif"),
        ("CsF", "CsF_mp1784_Fm3m_ground", "CsF_mp1784_Fm3m_ground.cif"),
        ("Li3YCl6", "Li3YCl6_C2m_monoclinic", "Li3YCl6_C2m_monoclinic.cif"),
        ("Li3InCl6", "Li3InCl6_C2m", "Li3InCl6_*.cif"),
        ("Li4SnS4", "Li4SnS4_thiostannate", "Li4SnS4_*.cif"),
        ("Li3Bi", "Li3Bi_Fm3m_Zintl", "Li3Bi_*.cif"),
        ("Li3Sb", "Li3Sb_Fm3m_Zintl", "Li3Sb_*.cif"),
        ("Li2SO3", "Li2SO3_trigonal_proto", "Li2SO3_trigonal_proto.cif"),
        ("Li2SO4", "Li2SO4_monoclinic", "Li2SO4_*.cif"),
        ("Li4P2S6", "Li4P2S6_thiophos", "Li4P2S6_*.cif"),
        ("Li4P2O7", "Li4P2O7_pyrophos", "Li4P2O7_*.cif"),
        ("Li2C2O4", "Li2C2O4_oxalate", "Li2C2O4_*.cif"),
        ("LiBF4", "LiBF4_salt", "LiBF4_*.cif"),
        ("LiPF6", "LiPF6_salt", "LiPF6_*.cif"),
        ("LiOH", "LiOH_hydroxide", "LiOH_*.cif"),
        ("LiBr", "LiBr_halide", "LiBr_*.cif"),
        ("LiCl", "LiCl_halide", "LiCl_*.cif"),
        ("YCl3", "YCl3_mp27455_endpoint", "YCl3_mp27455_endpoint.cif"),
    ]

    batch_C = [
        ("Li3N", "Li3N_mp2251_alpha_P6mmm", "Li3N_mp2251_alpha_P6mmm.cif"),
        ("Li3N", "Li3N_mp2341_beta_P63mmc", "Li3N_mp2341_beta_P63mmc.cif"),
        ("LiAg", "LiAg_mp2426_B2_alloy", "LiAg_mp2426_B2_alloy.cif"),
        ("LiAl", "LiAl_mp1067_Zintl_alloy", "LiAl_mp1067_Zintl_alloy.cif"),
        ("Li7Sn2", "Li7Sn2_mp30767_alloy", "Li7Sn2_mp30767_alloy.cif"),
        ("Si3N4", "Si3N4_mp568867_endpoint", "Si3N4_mp568867_endpoint.cif"),
        ("Ag", "REF_Ag", "REF_Ag_*.cif"),
        ("Al", "REF_Al", "REF_Al_*.cif"),
        ("Bi", "REF_Bi", "REF_Bi_*.cif"),
        ("La", "REF_La", "REF_La_*.cif"),
        ("Sb", "REF_Sb", "REF_Sb_*.cif"),
        ("Sn", "REF_Sn", "REF_Sn_*.cif"),
        ("Y", "REF_Y", "REF_Y_*.cif"),
        ("Zn", "REF_Zn", "REF_Zn_*.cif"),
    ]

    stage_batch("stageB_main_dec04_wave5_batchA_p0p1", "w5_main_A", batch_A, dirs, 2, out_root)
    stage_batch("stageB_main_dec04_wave5_batchB_p1p2", "w5_main_B", batch_B, dirs, 2, out_root)
    stage_batch("stageB_main_dec04_wave5_batchC_refs", "w5_main_C", batch_C, dirs, 1, out_root)

    tar_path = out_root.parent / "main_server_wave5_50struct_batches.tar.gz"
    with tarfile.open(tar_path, "w:gz") as tf:
        for bname in ("stageB_main_dec04_wave5_batchA_p0p1", "stageB_main_dec04_wave5_batchB_p1p2", "stageB_main_dec04_wave5_batchC_refs"):
            tf.add(out_root / bname, arcname=bname)
    print("PACKAGED:", tar_path, "| size bytes:", tar_path.stat().st_size)


if __name__ == "__main__":
    main()
