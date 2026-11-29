"""Bind the selected carbonate reduction witness to the current SEI voxel masks."""

import json

import numpy as np

from screen_ternary_carbonate_joint import OUT as JOINT
from screen_ternary_carbonate_local_stress import read_mask
from screen_ternary_carbonate_texture import MASK_DIR, ROOT, sha


RESULTS = ROOT / "results"
VOLUMES = RESULTS / "Li_contact_product_volume_v1.json"
VOLTAGES = RESULTS / "Li_contact_voltage_witnesses_v1.json"
OUT = RESULTS / "ternary_carbonate_Li_contact_audit_v1.json"
CALCULATION = "DFT_DERIVED:Li_reaction:Li2CO3_Li_reduction_diamond_witness"


def evidence(path, field):
    row, = (r for r in json.loads(path.read_bytes())[field] if r["calculation_id"] == CALCULATION)
    if sha(ROOT / row["source_audit"]) != row["source_audit_sha256"]:
        raise ValueError("Li-contact source audit hash differs")
    return row


def face_exposure(mask, label, thickness_nm):
    if not np.any(mask == label):
        return None
    layers = np.flatnonzero(np.any(mask == label, axis=(1, 2)))
    return dict(
        face_area_fraction_bottom_top=[float(np.mean(mask[face] == label)) for face in (0, -1)],
        minimum_projected_cover_nm_bottom_top=[
            float(layers[0] * thickness_nm / mask.shape[0]),
            float((mask.shape[0] - 1 - layers[-1]) * thickness_nm / mask.shape[0]),
        ],
    )


def main():
    joint = json.loads(JOINT.read_bytes())
    geometry = MASK_DIR / "comparison.json"
    if sha(geometry) != joint["source_hashes"][geometry.relative_to(ROOT).as_posix()]:
        raise ValueError("Joint shortlist geometry source differs")
    if joint["phase_order"] != ["LiF", "beta-Li3N", "Li2CO3"]:
        raise ValueError("Unexpected phase labels")
    source = json.loads(geometry.read_bytes())
    designs = {row["id"]: row for row in source["designs"]}
    volume_report = json.loads(VOLUMES.read_bytes())
    witness = evidence(VOLUMES, "reactions")
    voltage = evidence(VOLTAGES, "witnesses")
    if (witness["reaction"] != voltage["route"]
            or witness["source_audit_sha256"] != voltage["source_audit_sha256"]
            or not np.isclose(witness["selected_reaction_energy_eV"], voltage["eV_per_reaction_at_metallic_Li"],
                              atol=1e-9, rtol=0)):
        raise ValueError("Reaction energy and volume sources disagree")
    thickness = joint["scenario_conditions"]["inner_nm"]
    if thickness != volume_report["fixed_inner_layer_nm"]:
        raise ValueError("The dense volume budget uses a different inner layer")
    cap = volume_report["provisional_Li2O_volume_fraction_cap"]
    participants = {(x["side"], x["formula"]): x for x in witness["participants"]}
    if not participants["products", "C"]["geometry_id"].endswith(":C_diamond"):
        raise ValueError("The carbon product geometry is not the expected diamond reference")
    parent = participants["reactants", "Li2CO3"]
    oxide_factor = participants["products", "Li2O"]["coefficient"] * (
        participants["products", "Li2O"]["cm3_per_mol_formula"] / parent["cm3_per_mol_formula"]
    )
    if not np.isclose(cap / oxide_factor, witness["maximum_initial_parent_fraction_for_oxide_cap_fixed_80nm"],
                      atol=1e-12, rtol=0):
        raise ValueError("Dense oxide cap cross-check failed")
    results = []
    selected = set(joint["scenario_pareto_ids"])
    for candidate in joint["cases"]:
        if candidate["id"] not in selected:
            continue
        entry = designs[candidate["id"].split("/")[0]]
        mask = read_mask(entry)
        fractions = np.bincount(mask.ravel(), minlength=3) / mask.size
        if not np.array_equal(fractions, candidate["phase_fractions"]):
            raise ValueError("Candidate composition differs")
        starting_fraction = float(fractions[2])
        extent = starting_fraction * thickness * 1e-7 / parent["cm3_per_mol_formula"]
        inventory = {}
        for side, formula in (("products", "Li2O"), ("products", "C"), ("reactants", "Li")):
            phase = participants[side, formula]
            amount = extent * phase["coefficient"]
            inventory[formula] = dict(areal_loading_nmol_cm2=amount * 1e9,
                                      dense_equivalent_thickness_nm=amount * phase["cm3_per_mol_formula"] * 1e7,
                                      role="consumed" if side == "reactants" else "retained")
        oxide_fraction = starting_fraction * oxide_factor
        results.append(dict(
            id=candidate["id"], Li2CO3_starting_fraction=starting_fraction,
            carbonate_face_exposure=face_exposure(mask, 2, thickness),
            beta_face_exposure=face_exposure(mask, 1, thickness),
            full_conversion_inventory=inventory, oxide_fraction_of_fixed_inner_volume=oxide_fraction,
            full_conversion_exceeds_provisional_oxide_cap=oxide_fraction > cap,
            maximum_carbonate_conversion_fraction_at_cap=min(1., cap / oxide_fraction) if oxide_fraction else None,
            interface_stability_validated=False,
        ))
    if len(results) != len(selected):
        raise ValueError("Incomplete shortlist coverage")
    report = dict(
        scope="Direct mask-face exposure and dense retained products for the selected 0 K reduction route. "
              "Both faces are given because the voxel labels do not identify the metal-facing assembly orientation. "
              "Minimum cover is a projected distance, independent of reaction-front kinetics. "
              "Volume accounting retains products and fixes the target inner thickness.",
        source_hashes={p.relative_to(ROOT).as_posix(): sha(p) for p in (JOINT, VOLUMES, VOLTAGES, geometry)},
        selected_route=voltage["route"], carbon_product_model="diamond",
        energy_eV_per_balanced_reaction_at_metallic_Li=witness["selected_reaction_energy_eV"],
        provisional_Li2O_cap_fraction_of_fixed_inner_volume=cap, inner_layer_nm=thickness,
        direct_contact_and_kinetics_validated=False, results=results, qualified_candidates=[],
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in results:
        print(row["id"], row["carbonate_face_exposure"], row["oxide_fraction_of_fixed_inner_volume"],
              row["maximum_carbonate_conversion_fraction_at_cap"])


if __name__ == "__main__":
    main()
