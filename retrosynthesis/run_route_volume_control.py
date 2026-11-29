"""Run the preformed-material and nitrate controls with coupled film volume."""

import json
import math
from fractions import Fraction
from pathlib import Path

from retro_lp import checked_reactions, volume_evidence
from route_milp import solve_route

HERE = Path(__file__).resolve().parent
LIF, BETA, OXIDE = (("inner", name) for name in ("LiF_rocksalt", "Li3N_beta_ideal", "Li2O_antifluorite"))
SALT = "electrolyte", "LiNO3_liquid_formal"
METAL = "substrate", "Li_metal_bulk"


def run():
    config = json.loads((HERE / "target_LiF_Li3N.proposed.yaml").read_bytes())["inner"]
    catalog = json.loads((HERE / "reaction_stoichiometry.json").read_bytes())
    checked_reactions(catalog)
    source, = [edge for edge in catalog["reactions"] if edge["id"] == "nitrate_to_unspecified_nitride_net"]
    evidence = volume_evidence()
    weights = {key: Fraction(str(evidence[key[1]]["molar_volume_cm3_mol"])) / 100 for key in (LIF, BETA, OXIDE)}
    thickness = config["thickness_nm"]
    tolerance = 0.1  # nm, to accommodate the 1 nmol/cm² integer fixture grid.
    terminal, fractions = {}, {}
    for key in (LIF, BETA):
        row = config["phase_fraction"][key[1]]
        nominal, epsilon = (Fraction(str(row[name])) for name in ("nominal", "absolute_tolerance"))
        fractions[key] = (nominal-epsilon, nominal+epsilon)
        terminal[key] = tuple(bound*thickness/weights[key] for bound in fractions[key])
    caps = config["byproduct_fraction_caps"]
    fractions[OXIDE] = (0, Fraction(str(min(caps["Li2O"], config["total_non_target_fraction_cap"]))))
    terminal[OXIDE] = (0, fractions[OXIDE][1]*thickness/weights[OXIDE])
    coupled = [(weights, thickness-tolerance, thickness+tolerance)]
    for phase, (lo, hi) in fractions.items():
        for fraction, limits in ((lo, (0, None)), (hi, (None, 0))):
            expression = {key: (int(key == phase)-fraction)*weight for key, weight in weights.items()}
            coupled.append((expression, *limits))
    beta_feed, fluoride_feed = ("feed", BETA[1]), ("feed", LIF[1])
    edges = {
        "transfer_preformed_beta": dict(reactants={beta_feed: 1}, products={BETA: 1}, max_extent=100),
        "transfer_preformed_LiF": dict(reactants={fluoride_feed: 1}, products={LIF: 1}, max_extent=800),
        # Optimistic assumption for a rejection test. The literature net
        # relationship produces unspecified nitride, not verified beta.
        "optimistic_nitrate": dict(
            reactants={SALT: source["reactants"][SALT[1]], METAL: source["reactants"][METAL[1]]},
            products={BETA: source["products"]["Li3N_unspecified"], OXIDE: source["products"][OXIDE[1]]},
            max_extent=100,
        ),
    }
    stages = {"scaffold": ["transfer_preformed_beta"], "LiF_loading": ["transfer_preformed_LiF"]}
    slots = dict.fromkeys(stages, 1)
    before = {beta_feed: 100, fluoride_feed: 800}
    preformed = solve_route(before, stages, slots, edges, terminal, linear_terminal=coupled)
    if preformed is None:
        raise RuntimeError("The positive composition control should satisfy volume closure")
    steps, snapshots = preformed
    final = snapshots[-1]
    volume = sum(weight * final.get(key, 0) for key, weight in weights.items())
    # This stock satisfies both independent target load intervals but is too thin.
    deficient = {LIF: math.ceil(terminal[LIF][0]), BETA: math.ceil(terminal[BETA][0])}
    if solve_route(deficient, stages, slots, edges, terminal) is None or solve_route(
            deficient, stages, slots, edges, terminal, linear_terminal=coupled) is not None:
        raise RuntimeError("Independent loading constraints hid missing film volume")
    nitrate = solve_route(
        {SALT: 100, METAL: 800, fluoride_feed: 800}, {**stages, "scaffold": ["optimistic_nitrate"]},
        slots, edges, terminal, linear_terminal=coupled,
    )
    if nitrate is not None:
        raise RuntimeError("Nitrate with complete coproduct retention violated the oxide cap")
    return dict(
        scope="Integer areal-mole feasibility control using a dense LiF/ideal-beta/Li2O film. "
              "The positive control minimizes slot count, without ranking equal-length solutions. "
              "Other retained species would require separate volumes and constraints.",
        target_inner_thickness_nm=thickness, numerical_fixture_thickness_tolerance_nm=tolerance,
        phase_molar_volume_evidence=evidence, test_input_discretization_nmol_cm2=1,
        preformed_steps=steps, retained_thickness_nm=float(volume),
        terminal_nmol_cm2={key[1]: int(final.get(key, 0)) for key in weights},
        actual_retained_volume_fraction={key[1]: float(weight * final.get(key, 0)/volume) for key, weight in weights.items()},
        independent_loads_only_counterexample_nmol_cm2={key[1]: value for key, value in deficient.items()},
        independent_loads_only_counterexample_thickness_nm=float(sum(weights[key]*value for key, value in deficient.items())),
        insufficient_volume_control_rejected=True, optimistic_nitrate_all_retained_feasible=False,
        formation_process_validated=False,
    )


if __name__ == "__main__":
    report = run()
    (HERE / "v2_volume_controls.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(report["retained_thickness_nm"], report["terminal_nmol_cm2"])
