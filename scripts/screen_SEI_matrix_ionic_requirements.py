"""Invert transport requirements for the matched LiF, MgO and MgF2 voxel designs."""

import json

import numpy as np
from scipy.optimize import brentq

from audit_joint_SEI_voxel_evidence import EXPANDED, OUT as JOINT, ROOT, SOURCE, read_only, sha
from screen_partial_SEI_channel_blockage import OUT as TRANSPORT, solve

LOG_BOUNDS = (-9., -4.)


def matrix_requirement(voxels, beta_sigma, conditions, current):
    budget = conditions["film_budget_ohm_cm2"]

    def asr(log_sigma):
        return solve(voxels, np.array([10**log_sigma, beta_sigma]), conditions, current,
                     explicit_outer=True)[0]["film_ASR_ohm_cm2"]

    low, high = map(asr, LOG_BOUNDS)
    if high > low:
        raise ValueError("Higher matrix conductivity increased film resistance")
    required = None
    if low > budget >= high:
        root = brentq(lambda value: asr(value) - budget, *LOG_BOUNDS, xtol=1e-8)
        if abs(asr(root) - budget) > 1e-6:
            raise ValueError("Matrix conductivity threshold did not reproduce the budget")
        required = 10**root
    return dict(ASR_bounds_ohm_cm2=[low, high], matrix_sigma_threshold_S_cm=required,
                passes_at_lower_bracket=bool(low <= budget), passes_at_upper_bracket=bool(high <= budget))


def main():
    common = json.loads(JOINT.read_bytes())
    if sha(SOURCE) != common["input_database_sha256"]:
        raise ValueError("Mechanical candidate database has changed")
    assumptions = TRANSPORT / "comparison.json"
    reference = json.loads(assumptions.read_bytes())
    conditions = reference["test_conditions"]
    current = reference["current_mA_cm2"]
    beta_sigma = reference["scenario_ionic_conductivity_S_cm"]["beta_Li3N"]
    records = {}
    with read_only(SOURCE) as db:
        for identifier, payload in db.execute("SELECT id, evidence_json FROM voxel_elastic ORDER BY id"):
            row = json.loads(payload)
            fname = row["voxel_file"]
            matrix, beta = row["voxel_label_map"]
            if beta != "project_polymorph:beta_Li3N_ideal":
                raise ValueError("Unexpected nitride phase in matched geometry")
            records.setdefault(fname, {})[matrix] = dict(
                design_id=identifier, conditional_E_z_GPa=row["E_xyz_GPa"][2], elastic_scope=row["scope"],
            )
    rows = []
    for item in common["designs"]:
        fname = item["voxel_file"]
        path = EXPANDED / fname
        if sha(path) != item["voxel_sha256"] or len(records[fname]) != 3:
            raise ValueError("All three matrix candidates must share the verified mask")
        with np.load(path, allow_pickle=False) as arrays:
            voxels = arrays["phase_index_zyx"].repeat(2, 0).repeat(2, 1).repeat(2, 2)
        scenarios = []
        for sigma in (1e-6, 1e-5):
            result = matrix_requirement(voxels, beta_sigma, dict(conditions, assumed_outer_sigma_S_cm=sigma), current)
            scenarios.append(dict(outer_sigma_S_cm=sigma, **result))
        rows.append(dict(
            topology=item["topology"], voxel_file=fname, voxel_sha256=item["voxel_sha256"],
            nitride_fraction=item["beta_volume_fraction"], nitride_spans_thickness=item["finite_face_connectivity_xyz"]["z"],
            matrices=records[fname], scenarios=scenarios,
        ))
    assert len(rows) == 21 and sum(len(row["matrices"]) for row in rows) == 63
    report = dict(
        scope="Scalar conductivity inversion for a fixed geometry, 16 cubed inner grid, explicit outer layer, "
              "and the same assumed external local ASRs for each matrix. MgO and MgF2 elastic inputs remain "
              "literature-reference scenarios. Thresholds are requirements independent of matrix chemical identity.",
        source_joint_sha256=sha(JOINT), transport_inputs_sha256=sha(assumptions),
        matrix_scan_S_cm=[10**value for value in LOG_BOUNDS],
        assumed_beta_ionic_sigma_S_cm=beta_sigma, nominal_external_local_ASR_ohm_cm2=(
            conditions["assumed_sum_contact_ASR_ohm_cm2"]/2),
        ionic_budget_ohm_cm2=conditions["film_budget_ohm_cm2"], rows=rows, qualified_candidates=[],
    )
    output = ROOT / "results/SEI_matrix_ionic_requirements.json"
    output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("21 shared geometries and 63 geometric/material matches")
    for row in rows:
        if row["nitride_fraction"] == .125:
            print(row["topology"], row["scenarios"])


if __name__ == "__main__":
    main()
