"""Recompute the matched three-point AgF shear diagnostic from GPU archives."""

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.constants import electron_volt

from audit_AgF_PBE_shear_20261115 import ROOT, audit_points, sha

sys.path.insert(0, str(ROOT))
from sei import cauchy_to_second_piola


PACKAGE = ROOT / "deployment/AgF_PBE_on_HSE_parent_shear_GPU_v1"
REFERENCE = ROOT / "deployment/AgF_PBE_shear_controls_GPU_v1"
BASELINE_DIR = ROOT / "results/AgF_PBE_shear_raw_20261115"
DEST = ROOT / "results/AgF_PBE_on_HSE_parent_shear_GPU_v1"
SUBMISSION = ROOT / "results/AgF_PBE_on_HSE_parent_shear_submission.json"
BASELINE_JOBS = [196043, 196044, 196045, 196046, 196047, 196048, 196049, 196055, 196058, 196059, 195895]


def comparison(rows):
    if len(rows) != 3:
        raise ValueError("Exactly three strain points are required")
    negative, center, positive = sorted(rows, key=lambda row: row["entry"]["amplitude"])
    amplitudes = [row["entry"]["amplitude"] for row in (negative, center, positive)]
    if amplitudes != [-.01, 0., .01]:
        raise ValueError("Strain triplet is incomplete or asymmetric")
    vol = float(center["volume_A3"])
    stresses = []
    for row in (negative, center, positive):
        f = np.array(row["entry"]["deformation_gradient"])
        green = (f.T @ f - np.eye(3)) / 2
        expected = np.zeros((3, 3))
        expected[0, 1] = expected[1, 0] = row["entry"]["amplitude"] / 2
        if not np.allclose(green, expected, atol=1e-11, rtol=0):
            raise ValueError("Raw point belongs to a different applied strain convention")
        if not np.isclose(row["volume_A3"], np.linalg.det(f) * vol, atol=1e-6, rtol=0):
            raise ValueError("Unexpected raw strained cell volume")
        piola = cauchy_to_second_piola(row["Cauchy_tensile_GPa"], f)
        if not np.allclose(piola, piola.T, atol=1e-7, rtol=0):
            raise ValueError("Raw stress is not symmetric")
        stresses.append(piola)
    energy_slope = ((positive["free_energy_eV"] + negative["free_energy_eV"] - 2 * center["free_energy_eV"])
                    * electron_volt * 1e21 / (vol * .01**2))
    stress_slope = float((stresses[2][0, 1] - stresses[0][0, 1]) / .02)
    return {
        "free_energy_curvature_GPa": energy_slope,
        "PK2_shear_slope_GPa": stress_slope,
        "max_force_eV_A": max(row["max_force_eV_A"] for row in rows),
        "all_points_ionically_stationary_within_screen": all(row["max_force_eV_A"] <= .005 for row in rows),
        "two_observables_both_negative": max(energy_slope, stress_slope) < 0,
        "two_observables_both_positive": min(energy_slope, stress_slope) > 0,
        "center_mean_tensile_stress_GPa": float(np.trace(stresses[1]) / 3),
        "source_jobs": [row["source_job"] for row in (negative, center, positive)],
    }


def baseline():
    audited = json.loads((BASELINE_DIR / "energy_stress_crosscheck.json").read_bytes())
    baseline_rows = audit_points(REFERENCE, BASELINE_DIR, BASELINE_JOBS,
                                 expected_array=195895, retain_observables=True)
    result = comparison([row for row in baseline_rows if row["entry"]["group"] == "cutoff"])
    reference, = [row for row in audited["comparisons"] if row["group"] == "cutoff"]
    if (abs(result["free_energy_curvature_GPa"] - reference["energy_curvature_per_volume_GPa"]) > 1e-8
            or abs(result["PK2_shear_slope_GPa"] - reference["PK2_central_slope_GPa"]) > 1e-8):
        raise ValueError("Reconstructed PBE reference differs from the published local audit")
    return result


def slurm_rows(job):
    stdout = subprocess.check_output(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8", "battery-server",
         f"sacct -X -n -P -j {job} -o JobID%30,JobIDRaw%30,State,ExitCode"], text=True,
    )
    rows = [line.split("|") for line in stdout.splitlines() if line.strip()]
    samples = {}
    for task, raw_id, state, code in rows:
        match = re.fullmatch(rf"{job}_(\d+)", task)
        if match:
            index = int(match[1])
            if index in samples:
                raise ValueError("Ambiguous Slurm array-child accounting")
            samples[index] = dict(job_id=int(raw_id), state=state, exit_code=code)
    return {"parsed_children": samples, "sacct_text": stdout.strip()}


def audit(args):
    receipt = json.loads(SUBMISSION.read_text(encoding="utf-8-sig"))
    parent = receipt["job_id"]
    if not re.fullmatch(r"\d+", parent):
        raise ValueError("Invalid Slurm array ID in receipt")
    if sha((PACKAGE / "manifest.json").read_bytes()) != receipt["manifest_sha256"]:
        raise ValueError("Slurm shipment differs from the local frozen manifest")
    scheduled = slurm_rows(parent)
    rows = scheduled["parsed_children"]
    if set(rows) != {0, 1, 2} or any(row["state"] != "COMPLETED" or row["exit_code"] != "0:0"
                                     for row in rows.values()):
        print(json.dumps(dict(completed_triplet=False, **scheduled)))
        return
    original = baseline()
    jobs = [rows[index]["job_id"] for index in range(3)]
    raw = audit_points(PACKAGE, DEST, jobs, collect=args.collect, expected_array=int(parent),
                       retain_observables=True)
    new = comparison(raw)
    result = dict(
        baseline_PBE_parent=original, PBE_on_HSE_parent=new, raw_points=raw,
        scheduled_array=scheduled, source_submission_sha256=sha(SUBMISSION.read_bytes()),
        source_manifest_sha256=receipt["manifest_sha256"],
        observed_changes_GPa={key: new[key] - original[key] for key in
                              ("free_energy_curvature_GPa", "PK2_shear_slope_GPa")},
        stiffness_admitted=False, HSE_XC_effect_separately_validated=False,
        scope="Exact PBE cutoff/k mesh and applied strain comparison on two different frozen periodic parents. "
              "Outputs are a shear diagnostic at the sampled settings; neither a relaxed tensor on the "
              "HSE parent nor a controlled HSE-versus-PBE comparison is inferred.",
    )
    (DEST / "analysis.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(new, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--collect", action="store_true")
    parser.add_argument("--regression-baseline", action="store_true")
    options = parser.parse_args()
    if options.regression_baseline:
        print(json.dumps(baseline()))
    else:
        audit(options)
