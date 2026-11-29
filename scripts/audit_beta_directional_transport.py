"""Verify directional beta transport sweeps against the frozen Slurm inputs."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CASE = "beta_directional_transport_v1"


def read(path):
    return json.loads(path.read_bytes())


def main(folder):
    submission = read(ROOT / "results/beta_directional_transport_submission.json")
    manifest = (ROOT / "deployment" / CASE / "manifest.json").read_bytes()
    digest = hashlib.sha256(manifest).hexdigest()
    assert digest == submission["manifest_sha256"]
    cfg = json.loads(manifest)
    accounting = {}
    for line in (folder / "accounting.txt").read_text(encoding="utf-8-sig").splitlines():
        name, job, state, code, node = line.split("|")
        array, index = name.split("_")
        assert int(array) == submission["job"] and state == "COMPLETED" and code == "0:0"
        accounting[int(index)] = (int(job), node)
    assert set(accounting) == set(range(len(cfg["cases"])))
    budget = cfg["conditions"]["film_budget_ohm_cm2"]
    expected = {(grid, outer, contact) for grid in cfg["inner_grids"]
                for outer in cfg["outer_values"] for contact in cfg["contact_values"]}
    values, upper_asr = {}, {}
    for index, case in enumerate(cfg["cases"]):
        job, node = accounting[index]
        p = folder / f"job{job}.json"
        output = read(p)
        assert (output["job"], output["array_task"], output["case"]) == (job, index, case["id"])
        assert not output["properties_admitted"] and output["frozen_manifest_sha256"] == digest
        rows = {(r["inner_grid"], r["outer_sigma_S_cm"], r["local_ASR_each_beta_contact_ohm_cm2"]): r
                for r in output["rows"]}
        assert set(rows) == expected and len(rows) == len(output["rows"])
        for treatment, row in rows.items():
            threshold = row["beta_sigma_threshold_S_cm"]
            assert np.isfinite(row["film_ASR_at_bracket_ohm_cm2"]).all()
            a, b = row["film_ASR_at_bracket_ohm_cm2"]
            assert a >= b
            if threshold is not None:
                low, high = row["beta_sigma_bracket_S_cm"]
                assert low < threshold <= high and b <= budget < a
            values[(case["id"], treatment)] = threshold
            upper_asr[(case["id"], treatment)] = b
    prior = read(ROOT / "results/beta_ionic_requirement_cpu_grid_v2/analysis.json")
    assert prior["frozen_manifest_sha256"] == cfg["source_isotropic_manifest_sha256"]
    binary, = [r for r in prior["cases"] if r["candidate"] == "binary_columns/binary_reference"]
    for r in binary["treatments"] + binary["matched_baseline_grid"]:
        t = (r["inner_grid"], r["outer_sigma_S_cm"], r["local_ASR_each_beta_contact_ohm_cm2"])
        if t in expected:
            assert np.isclose(values[("columns/isotropic", t)], r["beta_sigma_threshold_S_cm"],
                              rtol=1e-9, atol=0)
    comparisons = []
    for t in sorted(expected):
        for mask in ("columns", "in_plane_ribbons"):
            v = {case["id"].split("/")[1]: values[(case["id"], t)]
                 for case in cfg["cases"] if case["id"].startswith(mask + "/")}
            high = {key: upper_asr[(f"{mask}/{key}", t)] for key in v}
            if all(x is not None for x in v.values()):
                assert v["through_c_slow"] <= v["isotropic"] <= v["through_c_fast"]
                assert v["in_plane_c_fast"] <= v["isotropic"] <= v["in_plane_c_slow"]
            comparisons.append(dict(mask=mask, grid=t[0], outer_sigma_S_cm=t[1],
                                    beta_contact_each_ohm_cm2=t[2], required_z_sigma_S_cm=v,
                                    film_ASR_at_upper_sigma_ohm_cm2=high))
    result = dict(source_manifest_sha256=digest, source_array=submission["job"],
                  properties_admitted=False, comparisons=comparisons)
    (folder / "directional_transport_audit.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main(Path(sys.argv[1]))
