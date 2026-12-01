"""Audit both xz amplitudes after all five PBE GPU calls close."""

import argparse
import json

import numpy as np
from ase.io import read
from scipy.constants import electron_volt

from audit_AgF_PBE_on_HSE_parent_shear import slurm_rows
from audit_AgF_PBE_shear_20261115 import audit_points, sha
from audit_AgF_HSE_shear_observables import ROOT, cauchy_to_second_piola
from prepare_AgF_same_frame_shear import NAME


PACKAGE = ROOT / "deployment" / NAME
DEST = ROOT / "results" / NAME
SUBMISSION = ROOT / "results/AgF_PBE_same_HSE_frames_GPU_submission.json"


def compare(rows, prior):
    negative, center, positive = sorted(rows, key=lambda row: row["entry"]["amplitude"])
    hminus, zero, hplus = [point["entry"]["amplitude"] for point in (negative, center, positive)]
    if not hminus < 0 < hplus or zero != 0 or abs(hplus + hminus) > 1e-9:
        raise ValueError("Uncentered or ambiguous xz strain triplet")
    cell = read(PACKAGE / center["entry"]["case"] / "POSCAR", format="vasp").cell
    stresses = []
    for point in (negative, center, positive):
        entry = point["entry"]
        point_cell = read(PACKAGE / entry["case"] / "POSCAR", format="vasp").cell
        f = np.linalg.solve(cell, point_cell).T
        expected = np.eye(3)
        expected[0, 2] = entry["amplitude"]
        if not np.allclose(f, expected, atol=1e-8, rtol=0):
            raise ValueError("The point does not implement the archived xz shear convention")
        stresses.append(cauchy_to_second_piola(point["Cauchy_tensile_GPa"], f))
    e0 = center["free_energy_eV"]
    secant_delta = (positive["free_energy_eV"] - e0)/hplus - (negative["free_energy_eV"] - e0)/hminus
    conversion = electron_volt * 1e21 / center["volume_A3"]
    energy = 2 * conversion * secant_delta / (hplus - hminus) - stresses[1][2, 2]
    stress = (stresses[2][0, 2] - stresses[0][0, 2]) / (hplus - hminus)
    old_energy, old_stress = prior["free_energy_curvature_corrected_GPa"], prior["PK2_central_shear_slope_GPa"]
    return dict(stage=prior["stage"], amplitude=hplus, PBE_curvature_GPa=float(energy),
                PBE_PK2_slope_GPa=float(stress), HSE_curvature_GPa=old_energy, HSE_PK2_slope_GPa=old_stress,
                sign_split_both_observables=bool(max(energy, stress) < 0 < min(old_energy, old_stress)),
                max_PBE_force_eV_A=max(point["max_force_eV_A"] for point in rows))


def audit(collect):
    submission = json.loads(SUBMISSION.read_bytes())
    manifest = (PACKAGE / "manifest.json").read_bytes()
    if sha(manifest) != submission["manifest_sha256"]:
        raise ValueError("Frozen manifest differs from the submission")
    parent = int(submission["job"])
    scheduled = slurm_rows(parent)
    children = scheduled["parsed_children"]
    if set(children) != set(range(5)) or any(r["state"] != "COMPLETED" or r["exit_code"] != "0:0" for r in children.values()):
        print(json.dumps(dict(points_closed=False, **scheduled)))
        return
    rows = audit_points(PACKAGE, DEST, [children[i]["job_id"] for i in range(5)],
                        collect=collect, expected_array=parent, retain_observables=True)
    pairs = [compare([r for r in rows if r["entry"]["stage"] == prior["stage"] or r["entry"]["sign"] == "center"], prior)
             for prior in json.loads(manifest)["HSE_reference"]]
    result = dict(points_closed=True, source_manifest_sha256=sha(manifest), scheduled_array=scheduled,
                  raw_points=rows, comparisons=pairs, full_tensor_admitted=False, fixed_basis_parity_verified=False)
    (DEST / "analysis.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(pairs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--collect", action="store_true")
    audit(parser.parse_args().collect)
