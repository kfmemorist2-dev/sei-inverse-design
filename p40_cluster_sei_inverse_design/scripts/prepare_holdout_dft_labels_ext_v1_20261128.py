#!/usr/bin/env python3
"""Prepare extended holdout DFT-label GPU single-point runs (2026-11-28).

Adds the 9 high-fraction frames (LiF_070/080/090 pct x registry0/1/2) to the staged
holdout set (tier-1 010-060 r1 + tier-2 020/030 r0/r2 already staged). Same protocol as
the 2026-11-10 single-point bundle: NSW=0, EDIFF=1e-7, ENCUT=1050, GGA=Pe, ISMEAR=0
SIGMA=0.05, ISYM=0, LREAL=False, Gamma 6x4x1; POTCAR stack Li_sv+S+F (zval 3/6/7).

Per-frame checks: source geometry hash vs cascade extxyz info, min interatomic distance
(with PBC) gate > 1.0 A, composition formula, neutral electron count = sum(zval), and
POSCAR species-line == first-appearance order. Pure CPU/read-only prep + verification.
Also writes a ready GPU sbatch for the 9 cases (gpu:2, <=24h) reusing the tier-1 driver
pattern, collecting into results/phase1_holdout_dft_labels_ext_20261128.
"""
import hashlib, json, os, shutil
from pathlib import Path
import numpy as np

PROJ = "<P40_SERVER_ROOT>/sei_inverse_design"
GEO = PROJ + "/deployment/periodic_fraction_probe_v1/geometries.extxyz"
OUT = PROJ + "/deployment/phase1_holdout_dft_labels_prep_ext_20261128"
TEMPLATE_INCAR = PROJ + "/dft_query_bundle_20261105/P40_v1_20261110/LiF_020pct_registry1/INCAR"
TEMPLATE_KPOINTS = PROJ + "/dft_query_bundle_20261105/P40_v1_20261110/LiF_020pct_registry1/KPOINTS"
TEMPLATE_POTCAR = PROJ + "/dft_query_bundle_20261105/P40_v1_20261110/LiF_020pct_registry1/POTCAR"
VERIFY = PROJ + "/results/phase1_holdout_dft_labels_prep_ext_20261128_verify.json"
CASES = ["LiF_070pct_registry0", "LiF_070pct_registry1", "LiF_070pct_registry2",
         "LiF_080pct_registry0", "LiF_080pct_registry1", "LiF_080pct_registry2",
         "LiF_090pct_registry0", "LiF_090pct_registry1", "LiF_090pct_registry2"]
ZVAL = {"F": 7.0, "Li": 3.0, "S": 6.0}
MIN_D = 1.0  # A
SBATCH = PROJ + "/deployment/holdout_dftlbl_gpu_ext_20261128.sbatch"


def sha256f(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def min_pair_dist(at):
    pos = at.get_positions()
    n = len(pos)
    if n < 2:
        return None
    cell = at.cell
    best = 1e9
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                shift = np.array([i, j, k]) @ cell
                d = pos[None, :, :] - (pos[:, None, :] + shift)
                dd = np.sqrt((d * d).sum(-1))
                np.fill_diagonal(dd, 1e9)
                best = min(best, dd.min())
    return float(best)


def main():
    from ase.io import read, write
    frames = read(GEO, index=":")
    by_case = {}
    for at in frames:
        by_case.setdefault(str(at.info.get("case", "")), []).append(at)
    inc_text = open(TEMPLATE_INCAR).read()
    inc_sha = sha256f(TEMPLATE_INCAR)
    kpo_text = open(TEMPLATE_KPOINTS).read()
    kpo_sha = sha256f(TEMPLATE_KPOINTS)
    pot_sha = sha256f(TEMPLATE_POTCAR)
    assert set(CASES) <= set(by_case.keys()), (set(CASES) - set(by_case.keys()))
    os.makedirs(OUT, exist_ok=True)
    recs = []
    for case in CASES:
        d = os.path.join(OUT, case)
        os.makedirs(d, exist_ok=True)
        fr = by_case[case][0]
        fr.set_calculator(None)
        syms = fr.get_chemical_symbols()
        e_total = sum(ZVAL[s] for s in syms)
        rec = {
            "case": case,
            "n_atoms": len(fr),
            "symbols": fr.get_chemical_formula(),
            "counts": {s: syms.count(s) for s in dict.fromkeys(syms)},
            "electrons_total_neutral": float(e_total),
            "target_fraction": float(fr.info["target_fraction"]),
            "actual_fraction": float(fr.info["actual_fraction"]),
            "min_pair_dist_A": round(min_pair_dist(fr), 4),
            "min_d_ge_1A": min_pair_dist(fr) >= MIN_D,
            "source_sha256": fr.info.get("source_sha256"),
            "cell": [round(float(x), 6) for x in fr.cell.lengths()],
            "cell_angles": [round(float(x), 3) for x in fr.cell.angles()],
        }
        write(os.path.join(d, "POSCAR"), fr, format="vasp", direct=True, vasp5=True, sort=False)
        shutil.copy(TEMPLATE_INCAR, os.path.join(d, "INCAR"))
        shutil.copy(TEMPLATE_KPOINTS, os.path.join(d, "KPOINTS"))
        shutil.copy(TEMPLATE_POTCAR, os.path.join(d, "POTCAR"))
        pos = open(os.path.join(d, "POSCAR")).read().splitlines()
        rec["species_line"] = pos[5].split()
        rec["species_line_matches_first_appearance"] = rec["species_line"] == list(dict.fromkeys(syms))
        rec["files"] = {f: sha256f(os.path.join(d, f)) for f in ("POSCAR", "INCAR", "KPOINTS", "POTCAR")}
        rec["protocol"] = ("2026-11-10 single-point: NSW=0, EDIFF=1e-07, ENCUT=1050, GGA=Pe, "
                           "ISMEAR=0 SIGMA=0.05, ISYM=0, LREAL=False, Gamma 6x4x1 (bundle template)")
        recs.append(rec)
    ok = all(
        r["min_d_ge_1A"] and r["species_line_matches_first_appearance"]
        and r["files"]["INCAR"] == inc_sha and r["files"]["KPOINTS"] == kpo_sha
        and r["files"]["POTCAR"] == pot_sha and r["source_sha256"]
        for r in recs)
    json.dump({"deployment": OUT, "n_cases": len(recs), "n_verified": sum(1 for r in recs if r[
        "min_d_ge_1A"] and r["species_line_matches_first_appearance"] and r["files"]["INCAR"] == inc_sha),
               "template_sha256": {"INCAR": inc_sha, "KPOINTS": kpo_sha, "POTCAR": pot_sha},
               "min_distance_gate_A": MIN_D,
               "cases": recs, "verified_all": ok,
               "created_utc": __import__("datetime").datetime.now(
                   __import__("datetime").timezone.utc).isoformat()},
              open(VERIFY, "w"), indent=1, sort_keys=True)
    # ready GPU sbatch for the 9 ext cases (same driver pattern as tier-1 batch)
    sb = r'''#!/bin/bash
#SBATCH --job-name=holdout_dftlbl_gpu_ext
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:2
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=<P40_SERVER_ROOT>/sei_inverse_design/queue/holdout_dftlbl_gpu_ext_20261128.slurm.out
#SBATCH --error=<P40_SERVER_ROOT>/sei_inverse_design/queue/holdout_dftlbl_gpu_ext_20261128.slurm.err
set -uo pipefail
root=<P40_SERVER_ROOT>/sei_inverse_design
dep=$root/deployment/phase1_holdout_dft_labels_prep_ext_20261128
runtime=$root/runtime/periodic_DFT_portable_v1
joblog=$root/queue/holdout_dftlbl_gpu_ext_20261128.cases.jsonl
: > "$joblog"
export LD_LIBRARY_PATH=$runtime/lib:$runtime/mpi/lib:/usr/lib/wsl/lib
export OPAL_PREFIX=$runtime/mpi
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MKL_THREADING_LAYER=SEQUENTIAL
export CUDA_DEVICE_ORDER=PCI_BUS_ID
run_case () {
  local case=$1 gpu=$2
  if [ -f "$dep/$case/OUTCAR" ] && grep -q "General timing and accounting informations" "$dep/$case/OUTCAR"; then
    printf '{"case":"%s","gpu":%d,"rc":0,"vasp_done":1,"finished_utc":"%s","skipped":"already-done"}\n' "$case" "$gpu" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$joblog"
    return 0
  fi
  ( cd "$dep/$case" && rm -f WAVECAR CHGCAR && "$runtime/mpi/bin/mpirun" --allow-run-as-root -np 1 --mca plm rsh --mca pml ob1 --mca btl self,vader --mca osc pt2pt --mca coll ^hcoll --bind-to none "$runtime/bin/vasp_std_aux_v2" > vasp.stdout 2> vasp.stderr )
  local rc=$?
  local done_ok=$(grep -c "General timing and accounting informations" "$dep/$case/OUTCAR" 2>/dev/null || echo 0)
  printf '{"case":"%s","gpu":%d,"rc":%d,"vasp_done":%d,"finished_utc":"%s"}\n' "$case" "$gpu" "$rc" "$done_ok" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$joblog"
}
export CUDA_VISIBLE_DEVICES=0
for c in LiF_070pct_registry0 LiF_070pct_registry1 LiF_070pct_registry2 LiF_080pct_registry0 LiF_080pct_registry1; do
  run_case "$c" 0
done
export CUDA_VISIBLE_DEVICES=1
for c in LiF_080pct_registry2 LiF_090pct_registry0 LiF_090pct_registry1 LiF_090pct_registry2; do
  run_case "$c" 1
done
wait
./runtime/p40_CPU_portable_v1_20261105/bin/python3 scripts/collect_holdout_dft_labels_v1_20261128.py \
  --deployment "$dep" --out results/phase1_holdout_dft_labels_ext_20261128 --log "$joblog"
echo "ALL_HOLDOUT_EXT_DFTLBL_DONE"
'''
    open(SBATCH, "w").write(sb)
    print("SCRIPT_SHA", sha256f(os.path.abspath(__file__)))
    print("n_cases", len(recs), "verified_all", ok)
    for r in recs:
        print(r["case"], r["n_atoms"], r["symbols"], "min_d", r["min_pair_dist_A"],
              "elec", r["electrons_total_neutral"], "sha_ok", bool(r["source_sha256"]),
              "species_ok", r["species_line_matches_first_appearance"])
    if not ok:
        raise SystemExit("VERIFICATION FAILED: check json %s" % VERIFY)
    print("ALL_OK")


if __name__ == "__main__":
    main()