import json
import unittest

from retro_lp import HERE, checked_reactions, run


class V0Fixtures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = run()

    def test_nitrate_stays_infeasible_with_independent_lif_supply(self):
        case = self.result["nitrate_only_nitride_source"]
        self.assertFalse(case["solver_feasible"])
        self.assertAlmostEqual(case["minimum_required_Li2O_fraction_from_beta_lower_bound"], 0.241622, places=5)

    def test_preformed_control_closes_volume_without_claiming_connectivity(self):
        case = self.result["nominal_preformed_composition_control"]
        self.assertTrue(case["solver_feasible"])
        self.assertAlmostEqual(sum(case["inner_fraction"].values()), 1)
        self.assertFalse(self.result["spatial_connectivity_evaluated"])

    def test_loadings_respect_volume_closure_and_oxide_cap(self):
        loads = self.result["areal_loading_nmol_cm2"]
        self.assertAlmostEqual(loads["LiF_rocksalt"]["max"], 703.59, places=2)
        self.assertAlmostEqual(loads["Li2O_antifluorite"]["max"], 26.85, places=2)

    def test_missing_oxide_rejects_unbalanced_reaction(self):
        catalog = json.loads((HERE / "reaction_stoichiometry.json").read_text(encoding="utf-8"))
        reaction = next(r for r in catalog["reactions"] if r["id"] == "nitrate_to_unspecified_nitride_net")
        del reaction["products"]["Li2O_antifluorite"]
        with self.assertRaisesRegex(ValueError, "Unbalanced reaction"):
            checked_reactions(catalog)

    def test_conclusion_survives_wider_beta_tolerance(self):
        rows = self.result["nitrate_beta_tolerance_sensitivity"]
        self.assertEqual(len(rows), 3)
        self.assertTrue(all(not row["all_oxide_retained_solver_feasible"] for row in rows))
        self.assertAlmostEqual(rows[-1]["minimum_generated_oxide_volume_relative_to_inner_budget"], 0.21478, places=5)


if __name__ == "__main__":
    unittest.main()
