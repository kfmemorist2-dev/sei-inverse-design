"""Unit tests for the anode gassing, moisture gradient, and Route A channel survival solver."""

import unittest

from analyze_gassing_water_and_channel_survival import (
    attribute_moisture_gradient_gassing,
    critical_water_ppm_ceilings,
    evaluate_water_impact_on_route_A,
    water_areal_inventory_nmol_cm2,
)


class GassingWaterBudgetTests(unittest.TestCase):
    def test_zero_water_gives_zero_water_derived_gas_and_corrosion(self):
        res = evaluate_water_impact_on_route_A(0.0, 40.0)
        self.assertEqual(res["water_inventory_nmol_cm2"], 0.0)
        self.assertEqual(res["H2_upper_bound_HF_cycle_nmol_cm2"], 0.0)
        self.assertFalse(res["risks_25pct_outlet_occlusion_via_HF"])
        self.assertFalse(res["exceeds_5volpct_non_target_cap_if_all_retained"])

    def test_flooded_coin_cell_vs_lean_pouch_water_ceilings_scale_inversely(self):
        lean = critical_water_ppm_ceilings(4.0)
        flooded = critical_water_ppm_ceilings(40.0)
        self.assertAlmostEqual(
            lean["recommended_strict_water_ppm_limit"] / flooded["recommended_strict_water_ppm_limit"],
            10.0,
            places=10,
        )
        # In flooded 40 uL/cm^2 testing, 50 ppm exceeds the 25% HF-plugging ceiling!
        check_50ppm = evaluate_water_impact_on_route_A(50.0, 40.0)
        self.assertTrue(check_50ppm["risks_25pct_outlet_occlusion_via_HF"])

    def test_moisture_gradient_attribution_separates_dual_mechanisms(self):
        # Synthetic batch where solvent electrochemical reduction yields 40 nmol/cm^2 (CO/C2H4)
        # AND each mol of H2O yields 0.5 mol H2
        samples = []
        for ppm in (10.0, 50.0, 150.0):
            n_w = water_areal_inventory_nmol_cm2(ppm, 20.0)
            samples.append(dict(
                condition="Li_soak",
                water_ppm=ppm,
                electrolyte_uL_cm2=20.0,
                gas_total_nmol_cm2=0.5 * n_w,
                gas_by_species_nmol_cm2={"H2": 0.5 * n_w},
            ))
            samples.append(dict(
                condition="formation",
                water_ppm=ppm,
                electrolyte_uL_cm2=20.0,
                gas_total_nmol_cm2=40.0 + 0.5 * n_w,
                gas_by_species_nmol_cm2={"H2": 0.5 * n_w, "C2H4": 25.0, "CO": 15.0},
            ))
        out = attribute_moisture_gradient_gassing(samples)
        self.assertEqual(out["primary_diagnosis"], "dual_mechanism_moisture_plus_intrinsic_solvent_reduction")
        f = out["condition_regressions"]["formation"]
        self.assertAlmostEqual(f["d_H2_d_H2O_mol_per_mol"], 0.5, places=9)
        self.assertAlmostEqual(f["zero_water_organic_gas_intercept_nmol_cm2"], 40.0, places=9)
        self.assertAlmostEqual(f["zero_water_H2_intercept_nmol_cm2"], 0.0, places=9)

    def test_species_exceeding_total_rejected(self):
        with self.assertRaises(ValueError):
            attribute_moisture_gradient_gassing([
                dict(condition="formation", water_ppm=10.0, electrolyte_uL_cm2=20.0,
                     gas_total_nmol_cm2=10.0, gas_by_species_nmol_cm2={"H2": 8.0, "CO": 5.0}),
                dict(condition="formation", water_ppm=50.0, electrolyte_uL_cm2=20.0,
                     gas_total_nmol_cm2=20.0, gas_by_species_nmol_cm2={"H2": 10.0}),
            ])


if __name__ == "__main__":
    unittest.main()
