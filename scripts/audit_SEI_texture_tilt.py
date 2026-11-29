"""Bind the Slurm tilt results and report sampled 100 GPa crossings."""

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from recheck_SEI_binary_texture import ROOT, read, sha, write


def main(folder):
    manifest = ROOT / "deployment/sei_binary_texture_tilt_v1/manifest.json"
    source = read(manifest)
    declaration = read(ROOT / "results/sei_binary_texture_tilt_submission.json")
    job = declaration["job"]
    raw = folder / f"job_{job}.json"
    result = read(raw)
    status = (folder / "accounting.txt").read_text(encoding="utf-8-sig").strip()
    if (not status.startswith(f"{job}|COMPLETED|0:0|") or result["job"] != job
            or result["manifest_sha256"] != declaration["manifest_sha256"] or sha(manifest) != result["manifest_sha256"]):
        raise ValueError("Results do not match a completed Slurm run and its frozen inputs")
    prior = read(ROOT / "results/sei_binary_texture_recheck_v1/sei_binary_texture_recheck_200244.json")
    previous = {row["design"]: row for row in prior["results"]}
    grouped = defaultdict(list)
    for row in result["results"]:
        for item in source["angle_cases"]:
            modulus = row["models"][item["key"]]["E_xyz_GPa"][2]
            group = row["topology"], item["beta_c_axis"], item["in_plane_azimuth_deg"]
            angle = item["tilt_from_111_deg"]
            grouped[group].append((angle, modulus))
            if angle == 0 and item["in_plane_azimuth_deg"] == 0:
                key = "LiF_111_beta_c_" + item["beta_c_axis"]
                assert np.isclose(modulus, previous[row["design"]]["models"][key]["E_xyz_GPa"][2], atol=1e-8, rtol=0)
    assert len(grouped) == 8 and set(map(len, grouped.values())) == {20}
    limit = source["E_gate_GPa"]
    curves = []
    for (topology, beta, azimuth), values in sorted(grouped.items()):
        values.sort()
        transitions = [(a[0], b[0]) for a, b in zip(values, values[1:])
                       if (a[1] >= limit) != (b[1] >= limit)]
        curves.append(dict(topology=topology, beta_c_axis=beta, azimuth_deg=azimuth,
                           sampled_crossing_brackets_deg=transitions, points_deg_and_GPa=values))
    report = dict(job=job, scheduler=status, source_sha256=sha(raw), curves=curves, gate_GPa=limit,
                  scope="Uniform crystal orientation along one tilt path, two azimuths, perfectly bonded elasticity.")
    write(folder / "sei_LiF_texture_tilt_audit.json", report)
    print(json.dumps([(r["topology"], r["beta_c_axis"], r["azimuth_deg"],
                       r["sampled_crossing_brackets_deg"]) for r in curves]))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
