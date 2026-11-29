"""Model ionic and electronic currents on matched candidate and outer-layer masks."""

import json

import numpy as np
from scipy.optimize import brentq

from compare_sei_3d import conductivity
from screen_ternary_carbonate_joint import OUT as JOINT
from screen_ternary_carbonate_local_stress import read_mask
from screen_ternary_carbonate_texture import MASK_DIR, OUT as TEXTURE, ROOT, sha


PRIOR = ROOT / "results/joint_SEI_ion_electron_requirements_v1/finite_inner_leakage.json"
OUT = ROOT / "results/ternary_carbonate_outer_electronic_leakage_v1"
ELECTRONIC_RESIDUE_CONTRAST = 1e6
IONIC_RESIDUE_CONTRAST = 100.


def footprint(face, phase):
    for y, x in np.ndindex(face.shape):
        tile = face[y:y + 2, x:x + 2]
        if tile.shape == (2, 2) and np.all(tile == phase):
            selection = np.zeros_like(face, dtype=bool)
            selection[y:y + 2, x:x + 2] = True
            return selection
    raise ValueError(f"No 2-by-2 outer-layer footprint above phase {phase}")


def placements(mask, outer_cells):
    shape = (outer_cells, *mask.shape[1:])
    empty = np.zeros(shape, dtype=bool)
    yield "intact", empty
    beta = footprint(mask[-1], 1)
    lif = footprint(mask[-1], 0)
    half = empty.copy()
    half[-outer_cells // 2:] = beta
    yield "blind_residue_above_beta", half
    for name, selection in (("through_residue_above_beta", beta), ("through_residue_above_LiF", lif)):
        yield name, np.broadcast_to(selection, shape)


def threshold(current, budget, sigma_outer):
    logs = [-2., 0., 2., 3., 4.]
    currents = [current(x) for x in logs]
    if not np.isfinite(currents).all() or any(b < a * (1 - 1e-7) for a, b in zip(currents, currents[1:])):
        raise ValueError("Electronic current is nonfinite or nonmonotonic")
    cut = None
    if currents[0] <= budget < currents[-1]:
        root = brentq(lambda x: current(x) - budget, logs[0], logs[-1], xtol=1e-7)
        if not np.isclose(current(root), budget, rtol=1e-6, atol=0):
            raise ValueError("Electronic budget crossing did not reproduce")
        cut = sigma_outer * 10**root
    return dict(assumed_inner_matrix_electronic_sigma_S_cm=[sigma_outer * 10**x for x in logs],
                predicted_current_A_cm2=currents, matrix_sigma_at_budget_S_cm=cut)


def main():
    joint, prior = (json.loads(p.read_bytes()) for p in (JOINT, PRIOR))
    geometry = MASK_DIR / "comparison.json"
    for p in (geometry, TEXTURE):
        if joint["source_hashes"][p.relative_to(ROOT).as_posix()] != sha(p):
            raise ValueError("Source geometry or texture differs")
    designs = {r["id"]: r for r in json.loads(geometry.read_bytes())["designs"]}
    textures = {(r["placement_mask"], r["texture"]): r["local_carbonate_sigma_ratio_zyx"]
                for r in json.loads(TEXTURE.read_bytes())["results"]}
    conditions = joint["scenario_conditions"]
    thickness = (conditions["inner_nm"] + conditions["outer_nm"]) * 1e-7
    outer_cm = conditions["outer_nm"] * 1e-7
    sigma_outer = prior["assumed_outer_matrix_electronic_sigma_S_cm"]
    voltage, budget = prior["bias_V"], prior["electronic_budget_A_cm2"]
    scale = min(joint["carbonate_fast_sigma_S_cm"])
    sigma_ion_outer = conditions["assumed_outer_sigma_S_cm"]
    ionic_contact = conditions["assumed_sum_contact_ASR_ohm_cm2"]
    selected = set(joint["scenario_pareto_ids"])
    rows, masks = [], {}
    for case in joint["cases"]:
        if case["id"] not in selected:
            continue
        name, texture = case["id"].split("/")
        inner = read_mask(designs[name])
        n_outer = inner.shape[0] * conditions["outer_nm"] / conditions["inner_nm"]
        if not n_outer.is_integer() or int(n_outer) % 2:
            raise ValueError("Expected equally spaced inner and outer voxels with an even outer depth")
        ionic_phases = np.vstack((np.repeat(np.asarray(joint["assumed_LiF_beta_sigma_S_cm"])[:, None], 3, axis=1),
                                  np.asarray(textures.get((name, texture), [1.] * 3)) * scale))
        ion_inner = ionic_phases[inner]
        masks[name + "_inner_zyx"] = inner
        for scenario, residue in placements(inner, int(n_outer)):
            masks[name + "_" + scenario] = residue
            ionic_relative = np.where(residue, IONIC_RESIDUE_CONTRAST, 1.)

            def film_asr(sigma):
                outer = sigma * ionic_relative
                field = np.concatenate((ion_inner, np.repeat(outer[..., None], 3, axis=-1)))
                return thickness / conductivity(field, 0) + ionic_contact

            ionic_asr = film_asr(sigma_ion_outer)
            ionic_budget = conditions["film_budget_ohm_cm2"]
            low_sigma, high_sigma = sigma_ion_outer / 100, sigma_ion_outer * 100
            outer_ionic_threshold = None
            if film_asr(low_sigma) >= ionic_budget >= film_asr(high_sigma):
                root = brentq(lambda log: film_asr(10**log) - ionic_budget,
                              np.log10(low_sigma), np.log10(high_sigma), xtol=1e-8)
                outer_ionic_threshold = 10**root
                if not np.isclose(film_asr(outer_ionic_threshold), ionic_budget, rtol=1e-7, atol=0):
                    raise ValueError("Ionic budget crossing did not reproduce")
            outer_relative = np.where(residue, ELECTRONIC_RESIDUE_CONTRAST, 1.)
            upper = voltage * sigma_outer * conductivity(outer_relative, 0) / outer_cm
            for contrast in (1., 100.):
                inner_relative = np.where(inner == 1, contrast, 1.)

                def current(log_ratio):
                    field = np.concatenate((inner_relative * 10**log_ratio, outer_relative))
                    return voltage * sigma_outer * conductivity(field, 0) / thickness

                electronic = threshold(current, budget, sigma_outer)
                if max(electronic["predicted_current_A_cm2"]) > upper * (1 + 1e-7):
                    raise ValueError("Current exceeds the ideal conducting inner-layer bound")
                if scenario == "intact" and contrast == 1:
                    expected = voltage / (conditions["inner_nm"] * 1e-7 /
                                          np.asarray(electronic["assumed_inner_matrix_electronic_sigma_S_cm"])
                                          + outer_cm / sigma_outer)
                    if not np.allclose(expected, electronic["predicted_current_A_cm2"], rtol=1e-7, atol=0):
                        raise ValueError("The intact uniform reference fails the analytical series solution")
                rows.append(dict(candidate=case["id"], outer_scenario=scenario, beta_electronic_contrast=contrast,
                                 ionic_film_ASR_ohm_cm2=ionic_asr,
                                 ionic_meets_screen=ionic_asr <= ionic_budget,
                                 outer_matrix_ionic_sigma_at_budget_S_cm=outer_ionic_threshold,
                                 sampled_ionic_threshold_bracket_S_cm=[low_sigma, high_sigma],
                                 electronic_ideal_inner_upper_A_cm2=upper,
                                 outer_residue_volume_fraction=float(residue.mean()), **electronic))
    if len(rows) != 8 * len(selected):
        raise ValueError("Incomplete candidate, defect, or contrast coverage")
    OUT.mkdir(exist_ok=True)
    raw = OUT / "outer_masks.npz"
    np.savez_compressed(raw, **masks)
    report = dict(
        scope="Coupled geometry with independent ionic and electronic Ohmic fields. Conductive residue is a "
              "hypothetical outer-layer inclusion. Contacts are ideal electronically and the ionic film includes "
              "the inherited scalar contact budget. The explicit outer voxels resolve ionic current spreading. "
              "Bulk electronic conductivities and actual defects remain unmeasured.",
        input_hashes={p.relative_to(ROOT).as_posix(): sha(p) for p in (JOINT, PRIOR, TEXTURE, geometry)},
        outer_masks_sha256=sha(raw), bias_V=voltage, leakage_budget_A_cm2=budget,
        assumed_outer_matrix_electronic_sigma_S_cm=sigma_outer, assumed_outer_matrix_ionic_sigma_S_cm=sigma_ion_outer,
        assumed_carbonate_fast_ionic_sigma_S_cm=scale, electronic_residue_contrast=ELECTRONIC_RESIDUE_CONTRAST,
        ionic_residue_contrast=IONIC_RESIDUE_CONTRAST, cases=rows, validated_electronic_conductivities=None,
    )
    (OUT / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"{len(rows)} coupled scenario rows audited")


if __name__ == "__main__":
    main()
