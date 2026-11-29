"""Rank all omitted Li sites after removing nitrogen-framework translation."""

import argparse
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from scipy.optimize import linear_sum_assignment


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OLD = RESULTS / "beta_P40_timeout_raw_20261124"
NEW = RESULTS / "beta_P40_continuation_raw_20261126"
REF = ROOT / "deployment/polymorph_vacancy_endpoints_v1/beta_Li3N_ideal_class0/perfect_reference_POSCAR"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def rank(raw, reference):
    atoms = read(io.StringIO(raw.decode()), format="vasp")
    assert np.allclose(atoms.cell, reference.cell, atol=1e-7, rtol=0)
    n_ref = reference.positions[reference.numbers == 7]
    n_actual = atoms.positions[atoms.numbers == 7]
    shifts, _ = find_mic(n_actual - n_ref, reference.cell, pbc=True)
    translation = shifts.mean(axis=0)
    li_ref = np.flatnonzero(reference.numbers == 3)
    li_actual = atoms.positions[atoms.numbers == 3] - translation
    assert len(li_actual) + 1 == len(li_ref)
    directions = li_actual[:, None, :] - reference.positions[li_ref]
    _, distances = find_mic(directions.reshape(-1, 3), reference.cell, pbc=True)
    cost = distances.reshape(len(li_actual), len(li_ref))
    rows = []
    for index, site in enumerate(li_ref):
        remaining = np.arange(len(li_ref)) != index
        d = cost[:, remaining]
        a, b = linear_sum_assignment(d**2)
        assigned = d[a, b]
        a1, b1 = linear_sum_assignment(d)
        rows.append(dict(site_zero_based=int(site), rms_A=float(np.sqrt(np.mean(assigned**2))),
                         max_A=float(assigned.max()), mean_absolute_A=float(d[a1, b1].mean())))
    ranked = sorted(rows, key=lambda r: r["rms_A"])
    best, alternative = ranked[:2]
    best_absolute = min(rows, key=lambda r: r["mean_absolute_A"])
    return dict(ranked_sites=ranked, RMS_gap_A=alternative["rms_A"]-best["rms_A"],
                metrics_agree=best_absolute["site_zero_based"] == best["site_zero_based"],
                framework_translation_A=translation.tolist(), geometric_matching_gate_passed=best["max_A"] <= .5)


def main(continuation, output):
    reference = read(REF, format="vasp")
    result = []
    old = json.loads((NEW / "beta_P40_predecessor_raw_replay_20261126.json").read_bytes())
    new = json.loads((continuation / "beta_P40_continue_raw_audit_20261126.json").read_bytes())
    for branch in ("negative_escape", "positive_escape"):
        before, = [row for row in old if row["branch"] == branch]
        after, = [row for row in new if row["branch"] == branch]
        stages = []
        for path, proof, points in ((OLD / f"job{before['job']}.zip", before["archive_sha256"], before["closed"]),
                                    (continuation / after["archive"], after["sha256"], after["raw_checks"])):
            assert sha(path.read_bytes()) == proof
            with ZipFile(path) as z:
                for point in points:
                    suffix = point["label"] + "/CONTCAR"
                    name, = [n for n in z.namelist() if n.endswith(suffix)]
                    geometry = z.read(name)
                    assert sha(geometry) == point["CONTCAR_sha256"]
                    stages.append(dict(chunk=point["label"], source_sha256=point["CONTCAR_sha256"],
                                       **rank(geometry, reference)))
        if len(stages) < 12 or [s["chunk"] for s in stages] != [f"relax_chunk_{i:02d}" for i in range(1, len(stages) + 1)]:
            raise ValueError("Raw archive coverage is incomplete or discontinuous")
        result.append(dict(branch=branch, stages=stages))
    output.write_text(json.dumps(dict(reference_sha256=sha(REF.read_bytes()), branches=result,
                                   scope="Geometric classification only; no endpoint stability admitted."),
                               indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in result:
        for stage in row["stages"]:
            print(row["branch"], stage["chunk"], stage["ranked_sites"][0]["site_zero_based"],
                  stage["ranked_sites"][1]["site_zero_based"], stage["RMS_gap_A"],
                  stage["ranked_sites"][0]["max_A"], stage["metrics_agree"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--continuation", type=Path, default=NEW)
    parser.add_argument("--output", type=Path, default=RESULTS / "beta_P40_vacancy_assignment_ranks_20261126.json")
    args = parser.parse_args()
    main(args.continuation, args.output)
