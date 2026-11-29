import json
import unittest
from pathlib import Path

from route_inventory import replay_route


class RouteInventoryTest(unittest.TestCase):
    def test_formal_nitrate_bookkeeping_requires_nitrite_before_deep_reduction(self):
        catalog = json.loads(Path(__file__).with_name("reaction_stoichiometry.json").read_text(encoding="utf-8"))
        ids = ("nitrate_to_nitrite", "nitrite_to_unspecified_nitride")
        # One notional compartment isolates ordering in this bookkeeping test.
        # The two published records have different scopes and do not validate a single process.
        reactions = {
            row["id"]: {
                side: {("fixture", name): count for name, count in row[side].items()}
                for side in ("reactants", "products")
            }
            for row in catalog["reactions"]
            if row["id"] in ids
        }
        initial = {("fixture", "LiNO3_liquid_formal"): 1, ("fixture", "Li_metal_bulk"): 8}
        stages = {"bookkeeping": ids}
        steps = [("bookkeeping", name, 1) for name in ids]
        snapshots = replay_route(initial, stages, reactions, steps)
        self.assertEqual(snapshots[-1][("fixture", "Li2O_antifluorite")], 3)
        self.assertEqual(snapshots[-1][("fixture", "Li3N_unspecified")], 1)
        with self.assertRaisesRegex(ValueError, "gross reactant demand"):
            replay_route(initial, stages, reactions, reversed(steps))

    def test_gross_reactant_required_even_when_cancelled_in_net(self):
        intermediate = ("inner", "I")
        other_compartment = ("outer", "I")
        edge = {"growth": {"reactants": {intermediate: 1}, "products": {intermediate: 1}}}
        with self.assertRaisesRegex(ValueError, "gross reactant demand"):
            replay_route({other_compartment: 1}, {"deposit": ["growth"]}, edge, [("deposit", "growth", 1)])

    def test_stage_restrictions_and_order(self):
        phase = ("inner", "stock")
        edge = {"reactants": {phase: 1}, "products": {phase: 1}}
        reactions = {"seed": edge, "grow": edge}
        stages = {"scaffold": ["seed"], "fluorinate": ["grow"]}
        with self.assertRaisesRegex(ValueError, "excluded"):
            replay_route({phase: 1}, stages, reactions, [("scaffold", "grow", 1)])
        with self.assertRaisesRegex(ValueError, "goes back"):
            replay_route({phase: 1}, stages, reactions, [("fluorinate", "grow", 1), ("scaffold", "seed", 1)])


if __name__ == "__main__":
    unittest.main()
