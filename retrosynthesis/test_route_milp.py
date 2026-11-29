import json
import math
import unittest
from pathlib import Path

from retro_lp import checked_reactions
from route_milp import solve_route

HERE = Path(__file__).resolve().parent
BRANCHES = ("nitrate_to_nitrite", "nitrite_to_unspecified_nitride")
NET = "nitrate_to_unspecified_nitride_net"
COMPARTMENT = "fixture"
NITRATE = COMPARTMENT, "LiNO3_liquid_formal"
LI = COMPARTMENT, "Li_metal_bulk"
NITRIDE = COMPARTMENT, "Li3N_unspecified"
OXIDE = COMPARTMENT, "Li2O_antifluorite"


def fixture_edges():
    catalog = json.loads((HERE / "reaction_stoichiometry.json").read_bytes())
    checked_reactions(catalog)
    return {
        row["id"]: {
            **{side: {(COMPARTMENT, name): amount for name, amount in row[side].items()}
               for side in ("reactants", "products")},
            "max_extent": 100,
        }
        for row in catalog["reactions"]
        if row["id"] in (*BRANCHES, NET)
    }


class RouteMILPTest(unittest.TestCase):
    def test_solver_finds_branch_order_from_one_stage(self):
        steps, inventory = solve_route({NITRATE: 1, LI: 8}, {"reduce": BRANCHES[::-1]},
                                       {"reduce": 2}, fixture_edges(), {NITRIDE: (1, 1)})
        self.assertEqual([edge for _, edge, _ in steps], list(BRANCHES))
        self.assertEqual(inventory[-1][OXIDE], 3)

    def test_reversing_fixed_stage_order_is_infeasible(self):
        self.assertIsNone(solve_route({NITRATE: 1, LI: 8},
                                      {"deep": BRANCHES[1:], "initial": BRANCHES[:1]},
                                      {"deep": 1, "initial": 1}, fixture_edges(), {NITRIDE: (1, 1)}))

    def test_oxide_cap_excludes_optimistic_nitrate_route(self):
        load = json.loads((HERE / "v0_result.json").read_bytes())["areal_loading_nmol_cm2"]
        # Treat all undetermined nitride as meeting the beta amount for this
        # deliberately optimistic inventory rejection, with one nmol/cm² ticks.
        low = math.ceil(load["Li3N_beta_ideal"]["min"])
        high = math.floor(load["Li3N_beta_ideal"]["max"])
        cap = math.floor(load["Li2O_antifluorite"]["max"])
        for allowed, slots in ((BRANCHES, 2), ((NET,), 1)):
            with self.subTest(allowed=allowed):
                initial = {NITRATE: 100, LI: 800}
                stages, counts = {"reduce": allowed}, {"reduce": slots}
                _, trace = solve_route(initial, stages, counts, fixture_edges(), {NITRIDE: (low, high)})
                self.assertGreaterEqual(trace[-1][OXIDE], 3 * low)
                self.assertIsNone(solve_route(initial, stages, counts, fixture_edges(),
                                              {NITRIDE: (low, high), OXIDE: (0, cap)}))

    def test_excludes_mixing_overall_and_branch_representations(self):
        stages = {"overall": [NET], "initial": BRANCHES[:1], "deep": BRANCHES[1:]}
        reactions = fixture_edges()
        for row in reactions.values():
            row["max_extent"] = 1
        counts = dict.fromkeys(stages, 1)
        target = {NITRIDE: (2, 2)}
        self.assertIsNotNone(solve_route({NITRATE: 2, LI: 16}, stages, counts, reactions, target))
        self.assertIsNone(solve_route({NITRATE: 2, LI: 16}, stages, counts, reactions, target,
                                      exclusive=[({NET}, set(BRANCHES))]))


if __name__ == "__main__":
    unittest.main()
