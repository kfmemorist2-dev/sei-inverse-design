"""Reconstruct work-conjugate HSE06 shear diagnostics from archived DFT frames."""

import hashlib
import json
import math
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.constants import electron_volt


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from sei import cauchy_to_second_piola

HSE = ROOT / "results/AgF_HSE_closed_raw_audit_v1/analysis.json"
PBE = ROOT / "results/AgF_PBE_shear_raw_20261115/energy_stress_crosscheck.json"
OUT = ROOT / "results/AgF_HSE_shear_observable_replay_v1.json"
PREFIX = "campaigns/hybrid_mechanics_v1/AgF/"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def matrix(state, key, shape):
    value = np.array([[float(v) for v in row.text.split()] for row in state.findall(key + "/v")])
    if value.shape != shape or not np.isfinite(value).all():
        raise ValueError(f"Unexpected XML matrix {key}")
    return value


def energy(state):
    value = float(state.find("energy/i[@name='e_fr_energy']").text)
    if not math.isfinite(value):
        raise ValueError("Missing HSE06 free energy")
    return value


def replay(xml, expected_amplitude):
    root = ET.fromstring(xml)
    frames = root.findall("calculation")
    lattice_key = "structure/crystal/varray[@name='basis']"
    position_key = "structure/varray[@name='positions']"
    stress_key = "varray[@name='stress']"
    reference = frames[0]
    cell = matrix(reference, lattice_key, (3, 3))
    positions = matrix(reference, position_key, (2, 3))
    reference_stress = -.1 * matrix(reference, stress_key, (3, 3))
    conversion = electron_volt * 1e21 / abs(np.linalg.det(cell))
    center_energy = energy(reference)
    pairs = {}
    for index, frame in enumerate(frames[1:], start=1):
        f = np.linalg.solve(cell, matrix(frame, lattice_key, (3, 3))).T
        deviation = f - np.eye(3)
        if np.max(np.abs(deviation)) < 1e-7:
            continue
        if np.count_nonzero(np.abs(deviation) > 1e-7) != 1:
            raise ValueError("Archived native calculation has unrecognized mixed strain")
        i, j = np.unravel_index(abs(deviation).argmax(), (3, 3))
        if i == j:  # Native normal-strain samples are outside this diagnostic.
            continue
        amplitude = float(deviation[i, j])
        if abs(abs(amplitude) - expected_amplitude) > 1e-7:
            raise ValueError("Shear amplitude differs from the executed native input")
        offset = matrix(frame, position_key, (2, 3)) - positions
        if np.max(np.abs(offset - np.rint(offset))) > 1e-7:
            raise ValueError("The selected cell-strain frame includes an internal displacement")
        stress = -.1 * matrix(frame, stress_key, (3, 3))
        second_piola = cauchy_to_second_piola(stress, f)
        pairs.setdefault((int(i), int(j)), []).append((amplitude, second_piola[i, j], energy(frame), index))
    if set(pairs) != {(1, 0), (2, 1), (0, 2)}:
        raise ValueError("Expected three independent Cartesian shear pairs")
    rows = []
    for (i, j), pair in sorted(pairs.items()):
        (hminus, stress_minus, e_minus, i_minus), (hplus, stress_plus, e_plus, i_plus) = sorted(pair)
        if not hminus < 0 < hplus or not math.isclose(hplus, -hminus, abs_tol=1e-9):
            raise ValueError("Native shear pair is not centered")
        # F = I + h e_i outer e_j adds a Green normal strain h^2/2 on
        # axis j. Subtract parent S_jj from the energy curvature so its
        # second derivative estimates the shear coefficient itself.
        paired_curvature = 2 * ((e_plus - center_energy) / hplus -
                                (e_minus - center_energy) / hminus) / (hplus - hminus)
        adjusted = conversion * paired_curvature - reference_stress[j, j]
        slope = (stress_plus - stress_minus) / (hplus - hminus)
        rows.append(dict(
            plane="xyz"[i] + "xyz"[j], strain_amplitude=hplus, XML_indices_zero_based=[i_minus, 0, i_plus],
            parent_normal_PK2_GPa=float(reference_stress[j, j]),
            free_energy_curvature_corrected_GPa=float(adjusted), PK2_central_shear_slope_GPa=float(slope),
            PK2_minus_free_energy_GPa=float(slope - adjusted),
        ))
    return rows


def audit():
    historical = json.loads(HSE.read_bytes())
    pbe = json.loads(PBE.read_bytes())
    archive = historical["source_archive_receipt"]
    path = ROOT / archive["local_file"]
    if path.stat().st_size != archive["bytes"] or sha(path.read_bytes()) != archive["sha256"]:
        raise ValueError("Archived HSE06 source differs")
    samples = []
    with ZipFile(path) as raw:
        for stage, amplitude in (("elastic", .015), ("elastic_halfstep", .0075)):
            xml = raw.read(PREFIX + stage + "/vasprun.xml")
            prior, = [row for row in historical["closed_stages"] if row["stage"] == stage]
            if sha(xml) != prior["XML_sha256"] or not prior["all_SCF_steps_verified"]:
                raise ValueError("Archived stage is not the audited closed HSE06 source")
            samples.append(dict(stage=stage, XML_sha256=sha(xml), shears=replay(xml, amplitude)))
    hse_positive = all(min(row["free_energy_curvature_corrected_GPa"], row["PK2_central_shear_slope_GPa"]) > 0
                       for stage in samples for row in stage["shears"])
    return dict(
        source_HSE_audit_sha256=sha(HSE.read_bytes()), source_HSE_archive=archive,
        source_PBE_audit_sha256=sha(PBE.read_bytes()), HSE_stage_shears=samples,
        all_archived_HSE_shear_probes_positive=hse_positive,
        all_tested_PBE_shear_probes_negative=pbe["both_observables_negative_at_all_tested_settings"],
        HSE_native_tensor_halfstep_relative_difference=historical["tensor_halfstep_relative_difference"],
        HSE_native_tensor_halfstep_gate_passed=historical["halfstep_QA_passed"],
        same_parent_geometry_and_settings_across_XC=False,
        full_HSE_elasticity_admitted=False, full_GPU_backend_certified=False,
        scope="Historical HSE06 two-atom parent, clamped fractional coordinates. Positive tested simple-shear "
              "diagnostics do not establish a converged tensor or stable phase. The separate PBE study uses a "
              "different relaxed parent and stencil, so this is not a controlled fixed-geometry functional comparison.",
    )


if __name__ == "__main__":
    result = audit()
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for run in result["HSE_stage_shears"]:
        for row in run["shears"]:
            print(run["stage"], row["plane"], row["free_energy_curvature_corrected_GPa"],
                  row["PK2_central_shear_slope_GPa"])
