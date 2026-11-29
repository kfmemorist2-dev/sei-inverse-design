"""Recover and audit ONLY public raw VASP evidence for P40 relax_chunk_17 (jobs 508 and 507)."""

import hashlib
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

PUBLIC = ("POSCAR", "CONTCAR", "INCAR", "KPOINTS", "OUTCAR", "OSZICAR", "vasprun.xml",
          "vasp.stdout", "GPU_backend.json", "input_text_encoding.json", "completed.json")
DEST = ROOT / "results/p40_beta_Li3N_507_508_chunk17_audit_20261127"


def main():
    # Clean any partial files from cancelled wildcard scp
    if DEST.exists():
        for p in DEST.rglob("*"):
            if p.is_file() and p.name in {"POTCAR", "WAVECAR", "CHGCAR", "CHG"}:
                p.unlink()
    DEST.mkdir(parents=True, exist_ok=True)

    remote_py = f"""import json, pathlib, zipfile, io, sys
root = pathlib.Path('<P40_ROOT>/sei_inverse_design')
case = 'beta_Li3N_negative_direction_escape_GPU_v1_P40_timeout_resume2'
pub = {PUBLIC!r}
out_zip = root / 'bundles' / case / 'chunk17_public_snapshot.zip'
out_zip.parent.mkdir(parents=True, exist_ok=True)
with zipfile.ZipFile(out_zip, 'w', zipfile.ZIP_DEFLATED) as z:
    z.write(root / 'deployment' / case / 'manifest.json', 'manifest.json')
    for branch, job in [('negative_escape', 508), ('positive_escape', 507)]:
        z.write(root / 'deployment' / case / branch / 'restart_POSCAR', f'{{branch}}/restart_POSCAR')
        z.write(root / 'deployment' / case / branch / 'INCAR', f'{{branch}}/INCAR')
        w = root / 'campaigns' / case / branch / f'job_{{job}}'
        z.write(w / 'status.json', f'{{branch}}/status.json')
        z.write(w / 'partial_result.json', f'{{branch}}/partial_result.json')
        for f in pub:
            z.write(w / 'relax_chunk_17' / f, f'{{branch}}/relax_chunk_17/{{f}}')
print(out_zip, out_zip.stat().st_size)
"""
    subprocess.run(["ssh", "-o", "BatchMode=yes", "aiuser@<GPU_NODE_P40>", "python3 -"], input=remote_py, text=True, check=True)
    local_zip = DEST / "chunk17_public_snapshot.zip"
    subprocess.run([
        "scp", "-o", "BatchMode=yes",
        "aiuser@<GPU_NODE_P40>:<P40_ROOT>/sei_inverse_design/bundles/beta_Li3N_negative_direction_escape_GPU_v1_P40_timeout_resume2/chunk17_public_snapshot.zip",
        str(local_zip),
    ], check=True)

    ref = read(ROOT / "deployment/polymorph_vacancy_endpoints_v1/beta_Li3N_ideal_class0/perfect_reference_POSCAR", format="vasp")
    summary = []
    with zipfile.ZipFile(local_zip) as z:
        cfg = json.loads(z.read("manifest.json"))
        sig = [
            dict(atomspertype=count, element=symbol, valence=p["ZVAL"], pseudopotential=p["TITEL"])
            for (symbol, count), p in zip(cfg["species_counts"], cfg["PAW_metadata"], strict=True)
        ]
        for branch, job in [("negative_escape", 508), ("positive_escape", 507)]:
            seed = read(io.StringIO(z.read(f"{branch}/restart_POSCAR").decode()), format="vasp")
            tmpl = Incar.from_str(z.read(f"{branch}/INCAR").decode())
            rows = json.loads(z.read(f"{branch}/partial_result.json"))
            pt17 = rows[0]
            assert pt17["label"] == "relax_chunk_17"
            audit_row, _, _ = replay(z, f"{branch}/", "relax_chunk_17", seed, dict(cfg, charge_e=-1), sig, tmpl, job, pt17)
            contcar_b = z.read(f"{branch}/relax_chunk_17/CONTCAR")
            rk = rank(contcar_b, ref)
            t1, t2 = rk["ranked_sites"][0], rk["ranked_sites"][1]
            entry = dict(
                branch=branch,
                job=job,
                replay_audit=audit_row,
                top1_vacancy_site=t1["site_zero_based"],
                top1_rms_A=t1["rms_A"],
                top1_max_A=t1["max_A"],
                top2_vacancy_site=t2["site_zero_based"],
                top2_rms_A=t2["rms_A"],
                RMS_gap_A=rk["RMS_gap_A"],
                metrics_agree=rk["metrics_agree"],
                geometric_matching_gate_passed=rk["geometric_matching_gate_passed"],
            )
            summary.append(entry)
            print(
                f"{branch} (job {job}) chunk17: E={audit_row['energy_eV']:.6f} eV, Fmax={audit_row['force_eV_A']:.6f} eV/A | "
                f"TOP1=site {t1['site_zero_based']} (rms={t1['rms_A']:.4f}, max={t1['max_A']:.4f} A) vs "
                f"TOP2=site {t2['site_zero_based']} (rms={t2['rms_A']:.4f} A), GAP={rk['RMS_gap_A']:.4f} A, gate_0p5A={rk['geometric_matching_gate_passed']}"
            )

    out_json = DEST / "chunk17_raw_audit_20261127.json"
    out_json.write_text(json.dumps(dict(snapshot_sha256=sha(local_zip.read_bytes()), branches=summary), indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
