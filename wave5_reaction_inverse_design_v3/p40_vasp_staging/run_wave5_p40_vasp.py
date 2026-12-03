#!/usr/bin/env python3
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
    es = re.findall(r"free  energy   TOTEN  =\s+([-0-9.]+)", txt)
    vols = re.findall(r"volume of cell :\s+([0-9.]+)", txt)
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
    kpts_auto = "Auto\n0\nGamma\n4 4 4\n0 0 0\n"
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
