"""Export SQLite-verified DFT stiffness tensors, parity references, and launch the 3x V100 3D SEI Atlas."""

from __future__ import annotations

import hashlib
import json
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "scripts", ROOT / "deployment/beta_directional_transport_v1"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from homogenize_sei_voxels import homogenize
from network_solver import conductivity, solve_voltage
from optimize_sei_composites import stiffness
from screen_ternary_oxide_location import orientation_cases
from sei import vrh

DB_PATH = ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite"
OUT_DIR = ROOT / "results/v100_3gpu_atlas_20261127"


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    phase_map = {
        "LiF": "COD:9008667",
        "beta_Li3N": "project_polymorph:beta_Li3N_ideal",
        "Li2O": "COD:9009059",
        "Li2S": "COD:9009060",
        "Li2CO3": "COD:9008283",
        "SG31_Li3PO4": "COD:9012500",
        "gamma_Li3PO4": "COD:9011924",
        "LiCl": "COD:9008665",
        "Ag": "COD:9008459",
        "Ag2S": "COD:9011414",
    }
    tensors = {}
    with closing(sqlite3.connect(DB_PATH.as_uri() + "?mode=ro", uri=True)) as db:
        for name, pid in phase_map.items():
            row = db.execute(
                """SELECT o.value_json, c.source_audit_path, c.source_audit_sha256
                   FROM property_observation o JOIN calculation_record c ON o.calculation_id=c.id
                   WHERE c.single_phase_id=? AND o.quantity='Cij'""",
                (pid,),
            ).fetchone()
            assert row is not None, f"Missing Cij for {name} ({pid})"
            c_raw = np.asarray(json.loads(row[0]), dtype=float)
            c_sym = 0.5 * (c_raw + c_raw.T)
            mod = vrh(c_sym)
            tensors[name] = dict(
                phase_id=pid,
                Cij_GPa=c_sym.tolist(),
                Cij_VRH_isotropic_GPa=stiffness(mod["B_GPa"], mod["G_GPa"]).tolist(),
                E_VRH_GPa=mod["E_GPa"],
                B_over_G=mod["B_over_G"],
                source_audit=row[1],
                source_audit_sha256=row[2],
            )

    # Also compute exact LiF [111] rotated tensor using project's 3-phase orientation_cases
    base_trio = np.array([tensors["LiF"]["Cij_GPa"], tensors["beta_Li3N"]["Cij_GPa"], tensors["Li2O"]["Cij_GPa"]])
    lif_111_trio = orientation_cases(base_trio)["LiF_111_beta_c_through"]
    lif_111_pair = lif_111_trio[:2]
    tensors["LiF"]["Cij_111_oriented_GPa"] = lif_111_trio[0].tolist()

    # Build frozen CPU parity benchmark for V100 GPUs (both 3D conduction w/ ASR and 3D periodic brick elasticity)
    rng = np.random.default_rng(20261127)
    parity_phase = rng.integers(0, 3, size=(10, 8, 8))
    parity_phase[0, 0, 0] = 1
    parity_phase[-1, 0, 0] = 2
    parity_sigmas = np.array([1.0e-9, 2.085e-4, 2.0e-6])
    parity_voxel_cm = 1.0e-6
    ref_cond = conductivity(
        parity_sigmas[parity_phase], 0, phase=parity_phase, voxel_cm=parity_voxel_cm,
        terminal_asr=(0.1 * (parity_phase[0] == 1), 0.0), interface_pairs_asr={(1, 2): 0.1},
        linear_solver=solve_voltage,
    )
    elast_labels = rng.integers(0, 2, size=(6, 6, 6))
    ref_cij = homogenize(elast_labels, lif_111_pair)

    payload = dict(
        generated_date="2026-11-27",
        database_sha256=hashlib.sha256(DB_PATH.read_bytes()).hexdigest(),
        phases=tensors,
        parity_reference=dict(
            conduction_phase_zyx=parity_phase.tolist(),
            conduction_sigmas=parity_sigmas.tolist(),
            conduction_voxel_cm=parity_voxel_cm,
            expected_effective_sigma_S_cm=float(ref_cond),
            elastic_labels_zyx=elast_labels.tolist(),
            elastic_tensors_GPa=lif_111_pair.tolist(),
            expected_Cij_GPa=ref_cij.tolist(),
        ),
    )
    out_file = OUT_DIR / "v100_phase_inputs_20261127.json"
    out_file.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("Exported:", out_file, "SHA256:", hashlib.sha256(out_file.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
