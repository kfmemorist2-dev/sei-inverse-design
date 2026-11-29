"""Check the 3D film transport ranking on a geometry-preserving refined mesh."""
import hashlib
import json

import numpy as np
from scipy.optimize import brentq

from compare_sei_3d import ROOT, conductivity
from evaluate_sei_contact_flux import flux_statistics


SOURCE = ROOT / "results/sei_three_phase_transport_v6"
MECHANICS = ROOT / "results/sei_bridge_mechanics_v7/summary.json"
OUT = ROOT / "results/sei_transport_mesh_v8"
GEOMETRIES = ("columns", "two_axis_bridge_wide_contacts")
TRIAL_OUTER_SIGMA = 8e-7


def digest(data):
    return hashlib.sha256(data).hexdigest()


def solve_film(mask, source, scenario, refinement):
    phase = mask
    for axis in range(3):
        phase = phase.repeat(refinement, axis=axis)
    h = source["voxel_nm"] * 1e-7 / refinement
    outer_count = round(source["outer_nm"] * 1e-7 / h)
    labels = np.concatenate((phase, np.full((outer_count, *phase.shape[1:]), 2, dtype=np.uint8)))
    inner = source["phase_conductivity_inputs"]
    base = np.array([inner["LiF"]["sigma_S_cm"], inner["beta_Li3N"]["sigma_S_cm"]])
    local = source["local_terminal_ASR_per_face_ohm_cm2"]
    contact = np.full(phase.shape[1:], local)
    side = round(contact.shape[0] * np.sqrt(source["blocked_patch_fraction"]))
    contact[:side, :side] = np.inf
    assert np.isclose(np.isinf(contact).mean(), source["blocked_patch_fraction"])
    pairs = {(0, 1): scenario["inner_LiF_Li3N_local_ASR"],
             (0, 2): scenario["inner_outer_local_ASR"],
             (1, 2): scenario["inner_outer_local_ASR"]}
    thickness = labels.shape[0] * h
    assert np.isclose(thickness, (source["inner_nm"] + source["outer_nm"]) * 1e-7)
    sample_cache = {}

    def evaluate(sigma):
        if sigma in sample_cache:
            return sample_cache[sigma]
        field = np.r_[base, sigma][labels]
        eff, flux_in, flux_out = conductivity(field, 0, phase=labels, voxel_cm=h,
                          interface_pairs_asr=pairs, terminal_asr=(contact, local), return_flux=True)
        assert not np.any(flux_in[np.isinf(contact)])
        shape = mask.shape[1:]
        def by_resolution(face):
            averaged = face.reshape(shape[0], refinement, shape[1], refinement).mean(axis=(1, 3))
            return dict(native=flux_statistics(face, source["current_mA_cm2"]),
                        averaged_at_original_face_size=flux_statistics(averaged, source["current_mA_cm2"]))
        result = dict(outer_sigma_S_cm=sigma, film_ASR_ohm_cm2=thickness/eff,
                      lithium_side=by_resolution(flux_in), electrolyte_side=by_resolution(flux_out))
        sample_cache[sigma] = result
        return result

    reference = evaluate(source["outer_reference_sigma_S_cm"])
    trial = evaluate(TRIAL_OUTER_SIGMA)
    budget = source["budget_ASR_ohm_cm2"]
    if refinement == 1:
        assert np.isclose(reference["film_ASR_ohm_cm2"], scenario["film_ASR_at_reference"], rtol=1e-9)
        minimum = scenario["minimum_outer_sigma_in_search_S_cm"]
    else:
        seed = scenario["minimum_outer_sigma_in_search_S_cm"]
        def residual(log_sigma):
            return evaluate(float(np.exp(log_sigma)))["film_ASR_ohm_cm2"] - budget
        lo, hi = np.log(seed / 2), np.log(seed * 2)
        if residual(lo) <= 0 or residual(hi) >= 0:
            lo, hi = np.log(source["outer_search_sigma_S_cm"])
        minimum = float(np.exp(brentq(residual, lo, hi, xtol=1e-8)))
    threshold = evaluate(minimum)
    assert abs(threshold["film_ASR_ohm_cm2"] - budget) < 1e-6
    return dict(grid_zyx=list(labels.shape), voxel_nm=source["voxel_nm"]/refinement,
                nitride_fraction=float(phase.mean()), reference=reference, trial=trial, at_budget=threshold)


def main():
    summary = (SOURCE / "summary.json").read_bytes()
    source = json.loads(summary)
    mechanical_bytes = MECHANICS.read_bytes()
    mechanical = json.loads(mechanical_bytes)
    assert mechanical["transport_summary_sha256"] == digest(summary)
    results = {}
    for name in GEOMETRIES:
        file = SOURCE / f"{name}.npz"
        voxel_digest = digest(file.read_bytes())
        recorded = next(row for row in mechanical["results"] if row["geometry"] == name)
        assert voxel_digest == recorded["voxels_sha256"]
        with np.load(file, allow_pickle=False) as data:
            mask = data["phase_index_zyx"]
        assert mask.shape == (16, 16, 16) and mask.mean() == .125
        scenario = next(row for row in source["results"][name]["scenarios"]
                        if row["scenario"] == "both_boundaries" and row["blocked_li_contact"])
        original = solve_film(mask, source, scenario, 1)
        print(name, "5 nm", original["reference"]["film_ASR_ohm_cm2"], flush=True)
        refined = solve_film(mask, source, scenario, 2)
        print(name, "2.5 nm", refined["reference"]["film_ASR_ohm_cm2"], flush=True)
        results[name] = dict(voxels_sha256=voxel_digest, original=original, refined=refined)
    report = dict(source_transport_sha256=digest(summary), source_mechanics_sha256=digest(mechanical_bytes),
                  phase_conductivity_inputs=source["phase_conductivity_inputs"],
                  local_terminal_ASR_per_face_ohm_cm2=source["local_terminal_ASR_per_face_ohm_cm2"],
                  blocked_patch_fraction=source["blocked_patch_fraction"], comparison=results,
                  scope="Same piecewise constant geometry and assumed interface law, with each original voxel "
                        "subdivided into eight. Local native-face peaks need not be converged; common-area "
                        "statistics average the refined contacts to the original area before computing peaks.")
    OUT.mkdir(exist_ok=True)
    (OUT / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")


if __name__ == "__main__":
    main()
