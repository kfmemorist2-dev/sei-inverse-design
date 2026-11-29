"""Report only derivatives supported by complete, raw-audited strain pairs."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from finite_strain_DFT_contract import ORDER, states
from sei import cauchy_to_second_piola, directional_young

SOURCE = ROOT / "results/carbonate_cut_precision_raw_20261120/precision_comparison.json"
OUT = SOURCE.parent / "audited_partial_strain_coverage.json"
VOIGT = ("xx", "yy", "zz", "yz", "xz", "xy")


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def block_metrics(a, b):
    a_sym, b_sym = [(m + m.T) / 2 for m in (a, b)]
    difference = b_sym - a_sym
    size = float(np.linalg.norm(difference, ord=2))
    eigen_before, eigen_after = [np.linalg.eigvalsh(m) for m in (a_sym, b_sym)]
    assert np.all(np.abs(eigen_after - eigen_before) <= size + 1e-9)
    return dict(
        baseline_symmetric_block_GPa=a_sym.tolist(), control_symmetric_block_GPa=b_sym.tolist(),
        baseline_raw_reciprocity_error_GPa=float(np.max(np.abs(a-a.T))),
        control_raw_reciprocity_error_GPa=float(np.max(np.abs(b-b.T))),
        maximum_absolute_raw_change_GPa=float(np.max(np.abs(b-a))),
        relative_symmetric_frobenius_change=float(np.linalg.norm(difference)/np.linalg.norm(a_sym)),
        max_restricted_quadratic_form_change_GPa=size,
        baseline_restricted_block_eigenvalues_GPa=eigen_before.tolist(),
        control_restricted_block_eigenvalues_GPa=eigen_after.tolist(),
    )


def directional_sensitivity(before, after):
    """Bound directional Young-modulus ratios from two positive 6x6 tangents."""
    before, after = [(matrix + matrix.T) / 2 for matrix in (before, after)]
    if any(np.linalg.eigvalsh(matrix).min() <= 0 for matrix in (before, after)):
        return {"available": False, "reason": "A symmetric tangent is not positive definite"}
    # If lower * C_baseline <= C_control <= upper * C_baseline as
    # quadratic forms, compliance reverses those inequalities. For every
    # unit uniaxial stress, its reciprocal compliance has the original bounds.
    lower, *_, upper = eigvalsh(after, before)
    axes = {
        "x": (1., 0., 0.), "y": (0., 1., 0.), "z": (0., 0., 1.),
        "xy_diagonal": (1., 1., 0.), "xz_diagonal": (1., 0., 1.),
        "yz_diagonal": (0., 1., 1.), "xyz_diagonal": (1., 1., 1.),
    }
    checks = {}
    for axis, direction in axes.items():
        reference = directional_young(before, np.array(direction))
        control = directional_young(after, np.array(direction))
        ratio = control / reference
        if not lower - 1e-10 <= ratio <= upper + 1e-10:
            raise ValueError("Directional compliance violates the quadratic-form bound")
        checks[axis] = dict(baseline_E_GPa=reference, control_E_GPa=control, control_to_baseline=ratio)
    return dict(
        available=True, all_directions_E_ratio_bound=[float(lower), float(upper)],
        max_bound_on_all_directions_relative_E_change=float(max(abs(lower - 1), abs(upper - 1))),
        cartesian_direction_checks=checks,
        scope="Comparison of two symmetric, complete six-direction tangents at this strain amplitude only. "
              "The bound covers changes caused by this control within this model; it is not an uncertainty "
              "bound for the physical modulus or the unfinished k-mesh control.",
    )


def summarize(source):
    details = {row["index"]: row for row in source["raw_points"]}
    assert sorted(details) == source["closed_indices"]
    model_refs = {(row["amplitude"], row["strain_component"]): row for row in source["matched_PK2_slope_components"]}
    pairs = []
    coverage = {}
    for before, after in zip(states()[::2], states()[1::2], strict=True):
        minus, plus = before["index"], after["index"]
        amplitude = after["magnitude"]
        component = after["component"]
        if minus not in details or plus not in details:
            pairs.append(dict(component=VOIGT[component], amplitude=amplitude, points=[minus, plus],
                              missing_points=[i for i in (minus, plus) if i not in details],
                              slope_admitted=False))
            continue
        selected = [details[minus], details[plus]]
        stress = []
        for spec, datum in zip((before, after), selected, strict=True):
            final = datum["stages"][-1]
            assert final["label"] == "final_static" and final["point_force_accepted"]
            pk2 = cauchy_to_second_piola(final["Cauchy_tensile_GPa"], spec["deformation_gradient"])[ORDER]
            assert np.allclose(pk2, datum["control_PK2_GPa"], atol=1e-10, rtol=0)
            stress.append(pk2)
        high = (stress[1] - stress[0]) / (2 * amplitude)
        reference = model_refs[(amplitude, component)]
        assert np.allclose(high, reference["control_slope_GPa"], atol=1e-8, rtol=0)
        base = np.array(reference["baseline_slope_GPa"])
        coverage[amplitude, component] = (base, high)
        pairs.append(dict(component=VOIGT[component], amplitude=amplitude, points=[minus, plus],
                          slope_admitted=True, baseline_PK2_tangent_column_GPa=base.tolist(),
                          control_PK2_tangent_column_GPa=high.tolist(),
                          maximum_absolute_difference_GPa=float(np.max(np.abs(high-base))),
                          actual_final_XML_sha256=[item["stages"][-1]["XML_sha256"] for item in selected]))

    restricted = {}
    for amplitude in (.005, .01):
        indices = [i for i in range(6) if (amplitude, i) in coverage]
        if not indices:
            continue
        before, after = (np.column_stack([coverage[amplitude, i][mode][indices] for i in indices])
                         for mode in (0, 1))
        restricted[str(amplitude)] = dict(verified_strain_components=[VOIGT[i] for i in indices],
                                          **block_metrics(before, after))
        if len(indices) == 6:
            restricted[str(amplitude)]["directional_E_sensitivity_diagnostic"] = directional_sensitivity(before, after)
    verified_pairs = [row for row in pairs if row["slope_admitted"]]
    return dict(
        variant=source["variant"], ENCUT_eV=source["ENCUT_eV"], kmesh=source["kmesh"],
        closed_indices=source["closed_indices"], closed_pair_count=len(verified_pairs),
        matched_pairs=pairs, restricted_strain_subspaces=restricted,
        full_tensor_comparison_available=source["full_tensor_comparison"] is not None,
    )


def main():
    payload = SOURCE.read_bytes()
    source = json.loads(payload)
    modes = {row["variant"]: summarize(row) for row in source["controls"]}
    report = dict(input_audit=SOURCE.relative_to(ROOT).as_posix(), input_audit_sha256=sha(payload),
                  variants=modes,
                  scope="Restricted projected tangent blocks assembled from complete raw-static pairs. A "
                        "positive restricted block proves positive quadratic energy only in that tested "
                        "strain subspace, with untested strain components suppressed. Neither a full "
                        "stability claim nor a replacement of the original tensor is authorized.",
                  new_full_elastic_tensor_admitted=False, new_Young_modulus_admitted=False)
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for key, row in modes.items():
        print(key, len(row["closed_indices"]), row["closed_pair_count"], row["restricted_strain_subspaces"])


if __name__ == "__main__":
    main()
