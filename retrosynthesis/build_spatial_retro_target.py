"""Couple an audited spatial SEI target to reaction and process gates."""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import label

from retro_lp import checked_reactions, volume_evidence
from run_route_volume_control import run


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent / "sei_inverse_design"


def read(path):
    return json.loads(path.read_bytes())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    path = PROJECT / "deployment/sei_binary_texture_tilt_v1/manifest.json"
    texture = PROJECT / "results/sei_LiF_texture_tilt_20261125/job_200309.json"
    transport = PROJECT / "results/beta_directional_transport_20261125/directional_transport_audit.json"
    cfg, mechanics, flow = map(read, (path, texture, transport))
    assert mechanics["manifest_sha256"] == sha(path)
    gate_cfg = PROJECT / "config/sei_inverse_targets_v1.json"
    gates = read(gate_cfg)
    target_yaml = HERE / "target_LiF_Li3N.proposed.yaml"
    target = read(target_yaml)
    cases = []
    for record in cfg["designs"]:
        mask_path = path.parent / record["voxel_file"]
        assert sha(mask_path) == record["voxel_sha256"]
        with np.load(mask_path, allow_pickle=False) as archive:
            mask = archive["phase_index_zyx"]
        domains, _ = label(mask == 1)
        connected = (set(domains[0].ravel()) & set(domains[-1].ravel())) - {0}
        spans_fraction = float(np.isin(domains[mask == 1], list(connected)).mean())
        assert np.mean(mask == 1) == .125 and connected
        mod, = [r for r in mechanics["results"] if r["design"] == record["design_id"]]
        transport_rows = [r for r in flow["comparisons"] if r["mask"] == record["topology"] and r["grid"] == 48]
        assert len(transport_rows) == 2
        cases.append(dict(
            topology=record["topology"], mask_sha256=sha(mask_path), shape=list(mask.shape),
            beta_flat_indices=np.flatnonzero(mask == 1).tolist(), beta_fraction=.125,
            beta_spanning_fraction=spans_fraction, beta_spanning_components=len(connected),
            Li_face_beta_fraction=float((mask[0] == 1).mean()),
            minimum_plane_beta_fraction=float((mask == 1).mean(axis=(1, 2)).min()),
            E_z_LiF_111_beta_c_through_GPa=mod["models"]["LiF_111_beta_c_through"]["E_xyz_GPa"][2],
            ionic=transport_rows,
        ))
    ref = volume_evidence()
    inner, outer = target["inner"], target["outer"]
    layers = int(inner["thickness_nm"])
    volume = lambda name: float(ref[name]["molar_volume_cm3_mol"])
    beta_stock = 100 * layers * .125 / volume("Li3N_beta_ideal")
    fluoride = 100 * layers * .875 / volume("LiF_rocksalt")
    oxide_cap = inner["byproduct_fraction_caps"]["Li2O"]
    oxide_moles = 100 * layers * oxide_cap / volume("Li2O_antifluorite")
    fixture = run()
    assert not fixture["optimistic_nitrate_all_retained_feasible"]
    assert fixture["insufficient_volume_control_rejected"]
    catalog = HERE / "reaction_stoichiometry.json"
    observations = HERE / "reaction_observations.json"
    stoichiometry = read(catalog)
    checked_reactions(stoichiometry)
    reactions = {
        "species": stoichiometry["species"],
        "balanced_hyperedges": [
            dict(edge, enabled_for_deterministic_route_A=False,
                 evaluation="stoichiometric_control" if "nitrate" in edge["id"] or "nitrite" in edge["id"]
                 else "thermal_condition_only")
            for edge in stoichiometry["reactions"]
        ],
        "observation_nodes": read(observations)["records"],
    }
    route = dict(
        A={
            "status": "process_precedent_with_unquantified_chemistry",
            "stages": [
                dict(id="scaffold", input="preformed beta-Li3N", output="inner spanning beta-Li3N",
                     required_retained_beta_nmol_cm2=beta_stock),
                dict(id="fluorination", input="fluorine-bearing electrolyte", output="matrix LiF",
                     required_retained_LiF_nmol_cm2=fluoride, competing_products=["Li2CO3", "Li2C2O4", "CO", "CO2"],
                     exact_electrochemical_edge_admitted=False),
                dict(id="outer", input="continuous compliant phase", output="wet outer film",
                     candidate_families=outer["candidate_families"]),
            ],
        },
        B={"status": "composition_feasible_preformed_control", "milp_replay": fixture},
        C={"status": "nitrate_all_Li2O_retained_infeasible", "beta_assignment_optimistic": True,
           "nominal_Li2O_nmol_cm2": 3 * beta_stock, "Li2O_cap_nmol_cm2": oxide_moles,
           "nominal_minimum_oxide_disposition_fraction": 1 - oxide_moles/(3*beta_stock)},
    )
    result = dict(
        target="LiF_111_beta_c_through_columns", status="first_demonstrator",
        geometry=dict(inner_nm=layers, outer_nm=20, voxel_nm=layers/8,
                      outer_continuity_required=True, candidate_cases=cases),
        gates=dict(temperature_K=gates["temperature_K"], current_density_mA_cm2=gates["current_density_mA_cm2"],
                   inner_E_z_min_GPa=gates["inner_min_GPa"], outer_wet_E_z_max_GPa=gates["outer_max_GPa"],
                   film_ASR_max_ohm_cm2=gates["sei_polarization_budget_mV"]/gates["current_density_mA_cm2"],
                   electronic_leakage_max_A_cm2=1e-5, leakage_bias_V=.1, metal_spanning_allowed=False,
                   product_fraction_caps=inner["byproduct_fraction_caps"],
                   fracture_and_adhesion_acceptance="pending_matched_experimental_reference"),
        routes=route,
        reaction_network=reactions,
        retained_phase_stock=dict(LiF_nmol_cm2=fluoride, beta_nmol_cm2=beta_stock, Li2O_cap_nmol_cm2=oxide_moles),
        route_A_feed_sensitivities=[dict(assumed_retention=r, preformed_beta_equivalent_nmol_cm2=beta_stock/r,
                                        fluorine_atom_feed_floor_nmol_cm2=fluoride/r) for r in (1., .75, .5, .25)],
        references=[
            "https://doi.org/10.1038/s41586-025-09675-8",
            "https://doi.org/10.1002/adfm.202520538",
            "https://doi.org/10.1038/s41565-024-01813-z",
            "https://doi.org/10.1021/acs.chemmater.6b02282",
        ],
        source_sha256={p.name: sha(p) for p in (path, texture, transport, gate_cfg, target_yaml, catalog, observations)},
        labels_for_network_training=dict(
            route_outcome_state="unmeasured", recipe_observations=0, experimental_3d_target_achieved=None,
            predictors=["phase_target", "voxel_topology", "precursor", "formation_potential_and_time",
                        "electrolyte_family", "measured_water", "temperature"],
            outcomes=["retained_beta_fraction", "beta_thickness_spanning_fraction", "inner_LiF_vol_fraction",
                      "wet_outer_E_z", "film_ASR", "electronic_leakage", "gas_species_and_areal_amount"],
            filter_chain=["condition_compatible_hyperedge", "element_charge_balance", "stage_inventory_MILP",
                          "forward_film_geometry", "property_gates"],
        ),
        synthesis_validated=False,
    )
    (HERE / "spatial_retro_target_20261126.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(dict(stock=result["retained_phase_stock"], cases=[c["topology"] for c in cases],
                          route_states={name: row["status"] for name, row in route.items()})))


if __name__ == "__main__":
    main()
