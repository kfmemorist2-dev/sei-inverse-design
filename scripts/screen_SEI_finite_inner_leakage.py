"""Resolve finite electronic resistance under the same outer defect geometries."""

import json

import numpy as np
from scipy.optimize import brentq

from compare_sei_3d import conductivity
from screen_SEI_ion_electron_requirements import OUT, sha
from screen_SEI_shared_outer_defects import OUT as JOINT, BANK


def main():
    joint = json.loads(JOINT.read_bytes())
    eref = OUT / "requirements.json"
    tref = BANK / "comparison.json"
    assert sha(eref.read_bytes()) == joint["source_electronic_sha256"]
    assert sha(tref.read_bytes()) == joint["source_transport_sha256"]
    e = json.loads(eref.read_bytes())
    t = json.loads(tref.read_bytes())
    ep = OUT / e["outer_barrier_mask_archive"]
    tp = BANK / t["voxel_and_flux_archive"]
    assert sha(ep.read_bytes()) == joint["geometry_archive_sha256"]
    assert sha(tp.read_bytes()) == t["archive_sha256"]
    with np.load(ep, allow_pickle=False) as a:
        defects = a["conductive_residue"]
    with np.load(tp, allow_pickle=False) as a:
        inner = a["phase_index_zyx"][0].repeat(2, 0).repeat(2, 1).repeat(2, 2)
    voltage = e["assumed_electronic_test_bias_V"]
    film_cm = sum(e["matched_model_thickness_nm"]) * 1e-7
    matrix_sigma = joint["assumed_outer_electronic_sigma_S_cm"]
    budget = joint["electronic_budget_A_cm2"]
    results = []
    matched = [r for r in joint["rows"] if r["outer_ionic_sigma_S_cm"] == 1e-5
               and (r["mask_index"] == 0 or (r["ionic_defect_to_outer_contrast"] == 100.
                                            and r["electronic_defect_to_outer_contrast"] == 1e6))]
    assert len(matched) == 7
    for row in matched:
        mask = defects[row["mask_index"]]
        outer = np.where(mask, row["electronic_defect_to_outer_contrast"], 1.)
        for contrast in (1., 100.):
            weights = np.where(inner == 1, contrast, 1.)

            def leakage(log_ratio):
                field = np.concatenate((weights * 10**log_ratio, outer))
                return voltage * matrix_sigma * conductivity(field, axis=0) / film_cm

            logs = np.array([-2., 0., 2., 3., 4.])
            currents = []
            for value in logs:
                try:
                    currents.append(leakage(value))
                except RuntimeError as error:
                    raise RuntimeError(f"Mask {row['mask_index']}, contrast {contrast}, inner ratio 1e{value:g}") from error
            currents = np.asarray(currents)
            upper = row["electronic_upper_current_A_cm2"]
            if np.any(np.diff(currents) < -upper*1e-8) or np.any(currents > upper * (1+1e-7)):
                raise ValueError("Finite-inner current violates monotonicity or the ideal-inner bound")
            if row["mask_index"] == 0 and contrast == 1.:
                resistance = (inner.shape[0] / 10**logs + outer.shape[0]) * film_cm / (inner.shape[0]+outer.shape[0])
                assert np.allclose(currents, voltage * matrix_sigma / resistance, rtol=1e-7, atol=0.)
            threshold = None
            if currents[0] <= budget < currents[-1]:
                root = brentq(lambda x: leakage(x) - budget, logs[0], logs[-1], xtol=1e-7)
                if not np.isclose(leakage(root), budget, rtol=1e-6, atol=0.):
                    raise ValueError("The current crossing did not replay")
                threshold = matrix_sigma * 10**root
            results.append(dict(
                mask_index=row["mask_index"], footprint_area_fraction=row["footprint_area_fraction"],
                penetration_depth_nm=row["penetration_depth_nm"], ionic_film_ASR_ohm_cm2=row["ionic_film_ASR_ohm_cm2"],
                nitride_to_inorganic_matrix_electronic_contrast=contrast,
                assumed_inner_matrix_electronic_sigma_S_cm=(matrix_sigma * 10**logs).tolist(),
                predicted_electronic_current_A_cm2=currents.tolist(), ideal_inner_current_upper_A_cm2=upper,
                crossing_inner_matrix_sigma_S_cm=threshold,
            ))
    report = dict(
        scope="Ohmic electron conduction through the retained 3D inner structure plus the matched outer defects, "
              "with ideal electronic contacts and no metallic residues inside the inner layer. Phase electronic "
              "conductivities are independent scenarios; the LiF and Li2O matrix share the varied coefficient.",
        source_joint_sha256=sha(JOINT.read_bytes()), electronic_budget_A_cm2=budget,
        bias_V=voltage, assumed_outer_matrix_electronic_sigma_S_cm=matrix_sigma, results=results,
        qualified_candidates=[],
    )
    (OUT / "finite_inner_leakage.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print([(r["mask_index"], r["nitride_to_inorganic_matrix_electronic_contrast"],
            r["crossing_inner_matrix_sigma_S_cm"]) for r in results])


if __name__ == "__main__":
    main()
