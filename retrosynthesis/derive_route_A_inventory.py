"""Translate the selected ternary voxel target into a traceable process inventory."""

import hashlib
import json

import numpy as np

from retro_lp import HERE, PHASES, PROJECT, checked_reactions, volume_evidence

GEOMETRY = PROJECT / "results/retro_target_geometry_evidence.json"
TARGET = HERE / "target_LiF_Li3N.proposed.yaml"
SOURCE = HERE / "reaction_observations.json"
STOICHIOMETRY = HERE / "reaction_stoichiometry.json"
DESIGN = "LiF_111_beta_c_through/0"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    geometry = json.loads(GEOMETRY.read_bytes())
    if sha(TARGET) != geometry["source_sha256"]["target"]:
        raise ValueError("Geometry screening used a different target")
    selected, = [row for row in geometry["evaluated_designs"] if row["design"] == DESIGN]
    performance, = [row for row in geometry["unblocked_mask_alternative_outer_scenario"]["designs"]
                    if row["design"] == DESIGN]
    assert selected["mesh_size"] == 32 and selected["composition_pass"] and selected["through_thickness_beta"]
    assert performance["passes_mechanical_threshold"]
    assert performance["film_ASR_ohm_cm2"] <= geometry["numerical_thresholds"]["ASR_max"]
    target = json.loads(TARGET.read_bytes())["inner"]
    evidence = volume_evidence()
    volumes = {phase: evidence[phase]["molar_volume_cm3_mol"] for phase in PHASES}
    fractions = selected["phase_fractions"]
    assert abs(sum(fractions.values()) - 1.) <= 1e-12
    thickness = target["thickness_nm"]
    loads = {key: thickness * fraction * 100 / volumes[key] for key, fraction in fractions.items()}
    assert all(np.isclose(loads[k], selected["phase_nmole_cm2"][k], rtol=1e-12) for k in loads)
    oxide_cap = min(target["byproduct_fraction_caps"]["Li2O"], target["total_non_target_fraction_cap"])
    cap_load = thickness*oxide_cap*100/volumes["Li2O_antifluorite"]
    exact_oxide = loads["Li2O_antifluorite"]
    beta = loads["Li3N_beta_ideal"]
    reaction = checked_reactions(json.loads(STOICHIOMETRY.read_bytes()))["nitrate_to_unspecified_nitride_net"]
    oxide_per_nitride = reaction["Li2O_antifluorite"]/reaction["Li3N_unspecified"]
    generated_oxide = oxide_per_nitride * beta
    observations = {row["id"]: row for row in json.loads(SOURCE.read_bytes())["records"]}
    fec = observations["fec_chemical_reduction"]
    assert any(row["name"] == "LiF" for row in fec["products"])
    fluorine = loads["LiF_rocksalt"]
    report = dict(
        scope="Dense 80 nm ternary target. Nominal material requirements and fluorine inventory bounds only. "
              "The selected texture and channel arrangement are geometric constraints. No yield or synthesis conditions inferred.",
        phase_fractions=fractions, target_design=DESIGN, grid_size=selected["mesh_size"],
        stage_requirements=dict(
            scaffold=dict(retained_beta_Li3N_nmol_cm2=beta, verified_thickness_spanning_required=True,
                          evidence=observations["vacancy_rich_beta_reference"]["source"]),
            fluorination=dict(target_retained_LiF_nmol_cm2=fluorine,
                              beta_phase_nmol_cm2_required_after_fluorination=beta,
                              process_precedent=observations["nitrogen_scaffold_then_electrochemical_lif"]["source"],
                              FEC_chemical_reduction_observation=fec["source"],
                              FEC_ideal_fluorine_inventory_floor_nmol_cm2=fluorine,
                              unmeasured_retention_sensitivity=[
                                  dict(fraction_of_feed_F_ending_as_inner_LiF=f, feed_F_nmol_cm2=fluorine/f)
                                  for f in (1., .5, .25)
                              ]),
            oxide=dict(target_retained_Li2O_nmol_cm2=exact_oxide, maximum_Li2O_nmol_cm2=cap_load,
                       headroom_nmol_cm2=cap_load-exact_oxide, source_route_verified=False),
        ),
        optimistic_nitrate_bookkeeping=dict(
            all_target_beta_from_nitrate_generated_Li2O_nmol_cm2=generated_oxide,
            minimum_disposition_fraction_to_reach_target_oxide=1-exact_oxide/generated_oxide,
            minimum_disposition_fraction_to_meet_oxide_cap=1-cap_load/generated_oxide,
            maximum_fraction_of_target_beta_from_nitrate_if_all_oxide_retained_and_no_other_oxide_source=exact_oxide/generated_oxide,
            crystal_assignment_verified=False, disposition_path_evidenced=False,
        ),
        model_performance=performance, source_sha256={p.name: sha(p) for p in (TARGET, GEOMETRY, SOURCE, STOICHIOMETRY)},
        laboratory_recipe_qualified=False,
    )
    if report["stage_requirements"]["oxide"]["headroom_nmol_cm2"] <= 0:
        raise ValueError("Selected target already consumes the oxide cap")
    output = HERE / "route_A_ternary_inventory.json"
    output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(loads, report["optimistic_nitrate_bookkeeping"])


if __name__ == "__main__":
    main()
