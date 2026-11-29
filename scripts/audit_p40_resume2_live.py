"""Generalized live raw-VASP chunk chain auditor for P40 Slurm array 507 (jobs 508 & 507, chunks 17..N).

Strictly enforces:
  1. Never downloads restricted POTCAR or large WAVECAR/CHGCAR.
  2. Replays every closed chunk (17..N) sequentially from immutable restart_POSCAR, verifying POSCAR->CONTCAR SHA-256 chain,
     PAW signature, NELECT, ENCUT, k-points, SCF < NELM, GPU backend, and residual force/stress.
  3. Ranks all 72 Li sites in perfect beta-Li3N (P6_3/mmc) on every chunk to track Wyckoff 2b -> 4f vacancy stabilization.
  4. Inspects live OSZICAR ionic-step progress of the currently executing chunk.
"""

from __future__ import annotations

import io
import json
import subprocess
import sys
import zipfile
from pathlib import Path

from ase.io import read
from pymatgen.io.vasp import Incar

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from audit_Li2O_80atom_endpoints_20261120 import replay, sha
from rank_beta_vacancy_assignments import rank

PUBLIC = (
    "POSCAR", "CONTCAR", "INCAR", "KPOINTS", "OUTCAR", "OSZICAR",
    "vasprun.xml", "vasp.stdout", "GPU_backend.json",
    "input_text_encoding.json", "completed.json",
)
CASE = "beta_Li3N_negative_direction_escape_GPU_v1_P40_timeout_resume2"
DEST = ROOT / "results/p40_beta_Li3N_507_508_live_audit_20261127"


def main() -> None:
    DEST.mkdir(parents=True, exist_ok=True)
    remote_py = f"""import json, pathlib, zipfile
root = pathlib.Path('<P40_ROOT>/sei_inverse_design')
case = {CASE!r}
pub = {PUBLIC!r}
out_zip = root / 'bundles' / case / 'live_public_chunks_snapshot.zip'
out_zip.parent.mkdir(parents=True, exist_ok=True)
live_info = {{}}
with zipfile.ZipFile(out_zip, 'w', zipfile.ZIP_DEFLATED) as z:
    z.write(root / 'deployment' / case / 'manifest.json', 'manifest.json')
    for branch, job in [('negative_escape', 508), ('positive_escape', 507)]:
        z.write(root / 'deployment' / case / branch / 'restart_POSCAR', f'{{branch}}/restart_POSCAR')
        z.write(root / 'deployment' / case / branch / 'INCAR', f'{{branch}}/INCAR')
        w = root / 'campaigns' / case / branch / f'job_{{job}}'
        for meta in ('status.json', 'partial_result.json', 'result.json'):
            mp = w / meta
            if mp.exists():
                z.write(mp, f'{{branch}}/{{meta}}')
        closed_chunks = []
        active_oszicar = None
        for d in sorted(w.glob('relax_chunk_*')):
            if (d / 'completed.json').exists():
                closed_chunks.append(d.name)
                for f in pub:
                    fp = d / f
                    if fp.exists():
                        z.write(fp, f'{{branch}}/{{d.name}}/{{f}}')
            elif (d / 'OSZICAR').exists():
                lines = [ln for ln in (d / 'OSZICAR').read_text(errors='ignore').splitlines() if 'F=' in ln]
                active_oszicar = {{'chunk': d.name, 'completed_ionic_steps_in_chunk': len(lines), 'last_F_line': lines[-1] if lines else None}}
        if (w / 'final_static' / 'completed.json').exists():
            for f in pub:
                fp = w / 'final_static' / f
                if fp.exists():
                    z.write(fp, f'{{branch}}/final_static/{{f}}')
        live_info[branch] = {{'job': job, 'closed_chunks': closed_chunks, 'active_chunk_progress': active_oszicar}}
    z.writestr('live_info.json', json.dumps(live_info, indent=2))
print(json.dumps(live_info))
"""
    proc = subprocess.run(
        ["ssh", "-o", "BatchMode=yes", "aiuser@<GPU_NODE_P40>", "python3 -"],
        input=remote_py, text=True, capture_output=True, check=True,
    )
    local_zip = DEST / "live_public_chunks_snapshot.zip"
    subprocess.run(
        [
            "scp", "-o", "BatchMode=yes",
            f"aiuser@<GPU_NODE_P40>:<P40_ROOT>/sei_inverse_design/bundles/{CASE}/live_public_chunks_snapshot.zip",
            str(local_zip),
        ],
        check=True,
    )

    ref = read(ROOT / "deployment/polymorph_vacancy_endpoints_v1/beta_Li3N_ideal_class0/perfect_reference_POSCAR", format="vasp")
    report_branches = []
    with zipfile.ZipFile(local_zip) as z:
        cfg = json.loads(z.read("manifest.json"))
        live_info = json.loads(z.read("live_info.json"))
        sig = [
            dict(atomspertype=count, element=symbol, valence=p["ZVAL"], pseudopotential=p["TITEL"])
            for (symbol, count), p in zip(cfg["species_counts"], cfg["PAW_metadata"], strict=True)
        ]
        for branch, job in [("negative_escape", 508), ("positive_escape", 507)]:
            expected_atoms = read(io.StringIO(z.read(f"{branch}/restart_POSCAR").decode()), format="vasp")
            tmpl = Incar.from_str(z.read(f"{branch}/INCAR").decode())
            rows_name = f"{branch}/result.json" if f"{branch}/result.json" in z.namelist() else f"{branch}/partial_result.json"
            part_rows = {r["label"]: r for r in json.loads(z.read(rows_name))}
            status = json.loads(z.read(f"{branch}/status.json"))

            chunk_audits = []
            for label in live_info[branch]["closed_chunks"]:
                audit_row, expected_atoms, _ = replay(
                    z, f"{branch}/", label, expected_atoms, dict(cfg, charge_e=-1), sig, tmpl, job, part_rows[label]
                )
                rk = rank(z.read(f"{branch}/{label}/CONTCAR"), ref)
                t1, t2 = rk["ranked_sites"][0], rk["ranked_sites"][1]
                chunk_audits.append(dict(
                    label=label,
                    replay_audit=audit_row,
                    top1_site=t1["site_zero_based"],
                    top1_wyckoff="2b" if t1["site_zero_based"] < 8 else ("4f" if t1["site_zero_based"] < 24 else "12k"),
                    top1_rms_A=t1["rms_A"],
                    top1_max_A=t1["max_A"],
                    top2_site=t2["site_zero_based"],
                    top2_rms_A=t2["rms_A"],
                    RMS_gap_A=rk["RMS_gap_A"],
                    metrics_agree=rk["metrics_agree"],
                    gate_0p5A=rk["geometric_matching_gate_passed"],
                    passes_endpoint_force_0p0005=audit_row["force_eV_A"] <= 0.0005,
                ))

            b_entry = dict(
                branch=branch,
                job=job,
                status=status,
                active_chunk_progress=live_info[branch]["active_chunk_progress"],
                closed_chunk_count_in_resume2=len(chunk_audits),
                total_closed_chunks_cumulative=16 + len(chunk_audits),
                chunk_audits=chunk_audits,
            )
            report_branches.append(b_entry)
            last = chunk_audits[-1] if chunk_audits else None
            act = live_info[branch]["active_chunk_progress"]
            if last:
                print(
                    f"[{branch} | job {job}] Cumulative chunks={16 + len(chunk_audits)} (latest={last['label']}): "
                    f"E={last['replay_audit']['energy_eV']:.6f} eV, Fmax={last['replay_audit']['force_eV_A']:.6f} eV/A, "
                    f"TOP1=site {last['top1_site']} ({last['top1_wyckoff']}, rms={last['top1_rms_A']:.4f} A, max={last['top1_max_A']:.4f} A), "
                    f"GAP={last['RMS_gap_A']:.4f} A | Active: {act}"
                )

    out_path = DEST / "p40_resume2_live_audit_latest.json"
    out_path.write_text(
        json.dumps(dict(snapshot_sha256=sha(local_zip.read_bytes()), branches=report_branches), indent=2) + "\n",
        encoding="utf-8",
    )
    print("Saved:", out_path)


if __name__ == "__main__":
    main()
