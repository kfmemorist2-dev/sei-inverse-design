"""Calculate literature-conditioned SEI transport scenarios and stoichiometric route checks."""
import hashlib
import json

import numpy as np

from compare_sei_3d import ROOT, conductivity
from screen_sei_inverse_design import atoms
from homogenize_sei_voxels import homogenize
from optimize_sei_composites import stiffness


def main():
    base = ROOT/"results"
    source = base/"composite_design_3d_v1"
    geometries = json.loads((source/"summary.json").read_bytes())["architectures"]
    mechanics = json.loads((base/"composite_3d_elastic_v1/summary.json").read_bytes())
    target = json.loads((ROOT/"config/sei_inverse_targets_v1.json").read_bytes())
    budget = target["sei_polarization_budget_mV"]/target["current_density_mA_cm2"]
    outer_budget = budget/2
    outer_nm, inner_nm = 20, 80
    evidence = {
        "LiF": dict(sigma_S_cm=1e-9, material="ex situ LiF film ~50 nm, through-film estimate",
                    source="https://doi.org/10.1073/pnas.1911017116"),
        "alpha_Li3N": dict(sigma_S_cm=5.767e-4, material="room-temperature bulk measurement",
                           source="https://doi.org/10.1039/C0EE00052C"),
        "beta_Li3N": dict(sigma_S_cm=2.085e-4, material="room-temperature bulk measurement",
                          source="https://doi.org/10.1039/C0EE00052C"),
    }
    low = evidence["LiF"]["sigma_S_cm"]
    beta_source = base/"beta_Li3N_native_GPU_raw_audit_v1/analysis.json"
    beta = json.loads(beta_source.read_bytes())
    assert beta["raw_native_tensor_audit_passed"] and beta["tensor_comparison"]["accepted"]
    lif = mechanics["phase_evidence"]["COD:9008667"]
    beta_tensors = np.array([stiffness(lif["B_GPa"], lif["G_GPa"]),
        stiffness(beta["properties"]["B_GPa"], beta["properties"]["G_GPa"])])
    scenarios = []
    beta_mechanics = []
    for row in geometries:
        with np.load(source/row["voxel_file"], allow_pickle=False) as z:
            mask = z["phase_index_zyx"].astype(bool)
        effective = homogenize(mask.astype(int), beta_tensors)
        beta_mechanics.append(dict(topology=row["id"], Cij_GPa=effective.tolist(),
                                   E_xyz_GPa=(1/np.diag(np.linalg.inv(effective))[:3]).tolist()))
        # Geometry sensitivity only: the 80 nm slab and 3D morphologies are idealized.
        for nitride in ("alpha_Li3N","beta_Li3N"):
            high = evidence[nitride]["sigma_S_cm"]
            sigma = conductivity(np.where(mask, high/low, 1.),0)*low
            aasr = inner_nm*1e-7/sigma
            margin = budget-aasr
            scenarios.append(dict(topology=row["id"], nitride_scenario=nitride,
               nitride_fraction=float(mask.mean()), measured_target_film=False,
               inner_bulk_sigma_z_S_cm=sigma, inner_bulk_ASR_ohm_cm2=aasr,
               meets_inner_half_budget_ideal_contacts=aasr<=budget-outer_budget,
               min_outer_sigma_with_zero_contact_ASR_S_cm=(outer_nm*1e-7/margin if margin>0 else None)))
    for case in ("alpha_Li3N","beta_Li3N"):
        rows = {p["topology"]:p for p in scenarios if p["nitride_scenario"]==case}
        high = evidence[case]["sigma_S_cm"]
        assert np.isclose(rows["columns"]["inner_bulk_sigma_z_S_cm"],.875*low+.125*high)
        assert np.isclose(rows["layers"]["inner_bulk_sigma_z_S_cm"],1/(.875/low+.125/high))
    routes = [
        dict(id="nitride_component_nitridation",reactants={"Li":6,"N2":1},products={"Li3N":2},
             source="https://doi.org/10.1021/acsami.3c04897", scope="reported nitride formation, ideal stoichiometry"),
        dict(id="argyrodite_complete_reduction_limit",reactants={"Li6PS5Cl":1,"Li":8},
             products={"Li2S":5,"LiCl":1,"Li3P":1},source="https://doi.org/10.1038/s41467-022-34855-9",
             scope="formal full lithiation to Li3P; study observes LixP. No prescribed layer order or yield"),
    ]
    for route in routes:
        assert atoms(route["reactants"]) == atoms(route["products"])
        route["balanced"] = True
        route["reaction_free_energy_eV"] = None
        route["kinetic_barrier_eV"] = None
    report = dict(budget_ASR_ohm_cm2=budget, literature=evidence, inner_nm=inner_nm, outer_nm=outer_nm,
                  outer_ASR_allocation_ohm_cm2=outer_budget,
                  outer_min_sigma_half_budget_S_cm=outer_nm*1e-7/outer_budget,
                  continuous_LiF_30nm_ASR_ohm_cm2=30e-7/low,
                  max_pure_LiF_thickness_using_entire_budget_nm=budget*low*1e7,
                  numerically_tested_scenarios=scenarios, reaction_checks=routes,
                  mechanics_LiF_Li2S=mechanics, mechanics_LiF_ideal_beta_Li3N=beta_mechanics,
                  beta_elastic_source=dict(path=beta_source.relative_to(ROOT).as_posix(),
                      sha256=hashlib.sha256(beta_source.read_bytes()).hexdigest(),
                      structure_scope=beta["structure_scope"]),
                  qualified_architectures=0,
                  recommended_experiment="LiF/Li3N mixed inner coating with connected nitride, compliant overlayer",
                  scope="LiF/beta-Li3N FEM uses ideal ordered beta elasticity. Nitride transport is a literature-conditioned "
                        "scenario with ideal interfaces and scalar conductivity, not a validated target film.")
    out = base/"composite_3d_elastic_v1"
    (out/"integrated_screen.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print("Continuous LiF 30 nm ASR:", report["continuous_LiF_30nm_ASR_ohm_cm2"])
    for row in scenarios:
        print(row["topology"],row["nitride_scenario"],round(row["inner_bulk_ASR_ohm_cm2"],3))


if __name__ == "__main__":
    main()
