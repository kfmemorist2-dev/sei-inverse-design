"""Unit tests for the periodic multi-site homogenized vacancy diffusivity and conductivity solver."""

import math
import unittest
import numpy as np

from periodic_kinetic_network import (
    KB_EV_K,
    conditional_ionic_conductivity,
    expand_undirected_hops_equal_sites,
    solve_periodic_vacancy_diffusivity,
)


class PeriodicKineticNetworkTests(unittest.TestCase):
    def test_simple_cubic_analytical_diffusivity(self):
        a = 3.0
        nu0 = 1.0e13
        eb = 0.30
        temp = 300.0
        cell = np.diag([a, a, a])
        sites = {0: [0.0, 0.0, 0.0]}
        hops = expand_undirected_hops_equal_sites([
            (0, 0, (1, 0, 0), eb),
            (0, 0, (0, 1, 0), eb),
            (0, 0, (0, 0, 1), eb),
        ])
        res = solve_periodic_vacancy_diffusivity(cell, sites, hops, temp, attempt_frequency_Hz=nu0)
        expected = nu0 * math.exp(-eb / (KB_EV_K * temp)) * (a ** 2) * 1e-16
        self.assertEqual(res["conducting_rank"], 3)
        self.assertTrue(res["topology"]["single_connected_lifted_periodic_graph"])
        self.assertAlmostEqual(res["D_vacancy_isotropic_cm2_s"], expected, places=22)
        np.testing.assert_allclose(res["D_vacancy_tensor_cm2_s"], np.eye(3) * expected, rtol=1e-12)
        self.assertAlmostEqual(res["sublattice_relaxation_factor_trace"], 1.0, places=12)

    def test_isolated_dimers_have_exact_zero_macroscopic_diffusivity(self):
        # Mimics SG31-Li3PO4 class 0: finite local jumps within unit cell, zero periodic translation!
        cell = np.diag([10.0, 10.0, 10.0])
        sites = {0: [0.2, 0.2, 0.2], 1: [0.5, 0.2, 0.2]}
        hops = expand_undirected_hops_equal_sites([(0, 1, (0, 0, 0), 0.25)])
        res = solve_periodic_vacancy_diffusivity(cell, sites, hops, 300.0)
        self.assertGreater(res["D_vacancy_uncorrelated_isotropic_cm2_s"], 1e-8)
        self.assertEqual(res["conducting_rank"], 0)
        self.assertEqual(res["D_vacancy_isotropic_cm2_s"], 0.0)
        np.testing.assert_allclose(res["D_vacancy_tensor_cm2_s"], np.zeros((3, 3)), atol=1e-30)

    def test_alternating_1d_barriers_obey_exact_harmonic_series_rate(self):
        # 1D chain of period a=4 A with two sites at x=0 and x=0.25*a (unequal spacing AND unequal barriers!)
        # Hop A: 0 -> 1 in cell 0 (dx = 1.0 A, barrier E1)
        # Hop B: 1 -> 0 in cell +1 (dx = 3.0 A, barrier E2)
        # Exact homogenized 1D random walk with equal site energies (p0=p1=1/2):
        # Effective period L = 4.0 A; harmonic conductance w_eff = 1 / (1/w1 + 1/w2) where w_k = 0.5 * Gamma_k
        # D_xx = w_eff * L^2 = 0.5 * (Gamma1 * Gamma2 / (Gamma1 + Gamma2)) * L^2
        a = 4.0
        temp = 300.0
        nu0 = 1.0e13
        e1, e2 = 0.20, 0.50
        cell = np.diag([a, 5.0, 5.0])
        sites = {0: [0.0, 0.0, 0.0], 1: [0.25, 0.0, 0.0]}
        hops = expand_undirected_hops_equal_sites([
            (0, 1, (0, 0, 0), e1),
            (1, 0, (1, 0, 0), e2),
        ])
        res = solve_periodic_vacancy_diffusivity(cell, sites, hops, temp, attempt_frequency_Hz=nu0)
        g1 = nu0 * math.exp(-e1 / (KB_EV_K * temp))
        g2 = nu0 * math.exp(-e2 / (KB_EV_K * temp))
        expected_dxx = 0.5 * (g1 * g2 / (g1 + g2)) * (a ** 2) * 1e-16
        self.assertEqual(res["conducting_rank"], 1)
        self.assertAlmostEqual(res["D_vacancy_tensor_cm2_s"][0][0], expected_dxx, delta=expected_dxx * 1e-10)
        # Uncorrelated estimate is dramatically larger because it ignores the 0.50 eV series bottleneck
        self.assertGreater(res["D_vacancy_uncorrelated_tensor_cm2_s"][0][0] / expected_dxx, 1e3)

    def test_detailed_balance_violation_raises(self):
        cell = np.diag([4.0, 4.0, 4.0])
        sites = {0: [0.0, 0.0, 0.0], 1: [0.5, 0.0, 0.0]}
        bad_hops = [
            dict(source=0, target=1, image=(0, 0, 0), barrier_eV=0.20),
            dict(source=1, target=0, image=(0, 0, 0), barrier_eV=0.35),
        ]
        with self.assertRaises(ValueError):
            solve_periodic_vacancy_diffusivity(cell, sites, bad_hops, 300.0, site_energies_eV={0: 0.0, 1: 0.0})

    def test_conditional_conductivity_never_admits_production(self):
        d_mat = np.eye(3) * 1.0e-7
        cond = conditional_ionic_conductivity(d_mat, cell_volume_A3=50.0, ideal_li_count_per_cell=4, temperature_K=298.15, vacancy_site_fraction=1e-3)
        self.assertFalse(cond["production_transport_admitted"])
        self.assertGreater(cond["sigma_isotropic_S_cm"], 0.0)

    def test_high_energy_saddle_site_eliminates_cleanly_under_detailed_balance(self):
        # 2-site cell where site 0 is ground state (E=0) with direct 1D hop E_direct=0.20 eV,
        # and site 1 is an unstable/high-energy state at E=0.40 eV with 0->1->0 barrier 0.40 eV.
        # Detailed balance guarantees p_eq(0) -> 1 and D_xx approaches the direct 0->0 channel!
        a = 3.5
        temp = 298.15
        nu0 = 1.0e13
        cell = np.diag([a, 4.0, 4.0])
        sites = {0: [0.0, 0.0, 0.0], 1: [0.5, 0.0, 0.0]}
        hops = [
            dict(source=0, target=0, image=(1, 0, 0), barrier_eV=0.20),
            dict(source=0, target=0, image=(-1, 0, 0), barrier_eV=0.20),
            dict(source=0, target=1, image=(0, 0, 0), barrier_eV=0.40),
            dict(source=1, target=0, image=(0, 0, 0), barrier_eV=0.0),
            dict(source=1, target=0, image=(1, 0, 0), barrier_eV=0.0),
            dict(source=0, target=1, image=(-1, 0, 0), barrier_eV=0.40),
        ]
        res = solve_periodic_vacancy_diffusivity(cell, sites, hops, temp, site_energies_eV={0: 0.0, 1: 0.40}, attempt_frequency_Hz=nu0)
        d_direct = nu0 * math.exp(-0.20 / (KB_EV_K * temp)) * (a ** 2) * 1e-16
        self.assertAlmostEqual(res["D_vacancy_tensor_cm2_s"][0][0], d_direct, delta=d_direct * 1e-3)


if __name__ == "__main__":
    unittest.main()
