"""Post-process verified linear-elastic stress fields under mixed traction."""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


ROOT = Path(__file__).resolve().parents[1]
CFG = ROOT / "deployment/sei_carbonate_texture_stress_v1/manifest.json"
SOURCE = ROOT / "results/sei_carbonate_texture_stress_20261125"
OUT = ROOT / "results/sei_texture_mixed_loading_20261126.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    cfg = json.loads(CFG.read_bytes())
    result_file = SOURCE / "job_200314.json"
    fields = SOURCE / "job_200314.npz"
    result = json.loads(result_file.read_bytes())
    assert sha(CFG) == result["manifest_sha256"] and sha(fields) == result["field_sha256"]
    rows = []
    with np.load(fields, allow_pickle=False) as archive:
        for case in cfg["cases"]:
            mask_file = CFG.parent / case["mask"]
            assert sha(mask_file) == cfg["files"][case["mask"]]
            with np.load(mask_file, allow_pickle=False) as raw:
                mask = raw["phase_index_zyx"]
            for axis, n in enumerate(mask.shape):
                mask = mask.repeat(cfg["grid"] // n, axis=axis)
            sources = {}
            for row in result["rows"]:
                if row["case"] != case["id"]:
                    continue
                field = archive[row["field"]].astype(float)
                assert np.allclose(field.mean(axis=(0, 1)), cfg["loads"][row["load"]], atol=1e-7)
                data = field[mask.ravel() == 1]
                stress = data[..., [[0, 5, 4], [5, 1, 3], [4, 3, 2]]]
                assert np.isclose(np.quantile(np.linalg.eigvalsh(stress)[..., -1], .95),
                                  row["beta_principal_tension_p95_GPa"], atol=1e-7)
                sources[row["texture"], row["load"]] = stress

            def p95(degrees, texture, sign):
                angle = np.deg2rad(degrees)
                normal = sources[texture, "through_thickness_tension"]
                shear = sources[texture, "through_thickness_x_shear"]
                local = np.cos(angle) * normal + sign * np.sin(angle) * shear
                return float(np.quantile(np.linalg.eigvalsh(local)[..., -1], .95))

            for sign in (-1, 1):
                scan = [dict(angle_deg=int(a), LiF_001_beta_principal_tension_p95_GPa=p95(a, "LiF_001", sign),
                             LiF_111_beta_principal_tension_p95_GPa=p95(a, "LiF_111", sign))
                        for a in range(0, 91, 5)]
                delta = lambda a: p95(a, "LiF_111", sign) - p95(a, "LiF_001", sign)
                crossings = []
                for a in range(0, 90, 5):
                    if delta(a) * delta(a + 5) < 0:
                        crossing = brentq(delta, a, a + 5, xtol=1e-5)
                        assert abs(delta(crossing)) < 1e-7
                        crossings.append(dict(sample_bracket_deg=[a, a+5], interpolated_deg=crossing,
                                              shear_to_tension=float(np.tan(np.deg2rad(crossing)))))
                rows.append(dict(candidate=case["id"], phase_fractions=case["fractions"],
                                 shear_sign=sign, values=scan, crossovers=crossings))
    OUT.write_text(json.dumps(dict(
        source_manifest_sha256=sha(CFG), source_result_sha256=sha(result_file), source_field_sha256=sha(fields),
        cases=rows, scope="Linear superposition under unit resultant traction; no failure criterion applied."),
        indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in rows:
        print(row["candidate"], row["shear_sign"], row["crossovers"])


if __name__ == "__main__":
    main()
