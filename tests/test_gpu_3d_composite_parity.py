"""Numerical parity tests verifying gpu_3d_composite_multiphysics against CPU reference solvers."""

import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "scripts", ROOT / "deployment/beta_directional_transport_v1"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from gpu_3d_composite_multiphysics import (
    homogenize_elasticity_3d_torch,
    solve_conduction_3d_torch,
)
from homogenize_sei_voxels import homogenize
from network_solver import conductivity, solve_voltage
from optimize_sei_composites import stiffness


class GPU3DCompositeParityTests(unittest.TestCase):
    def test_conduction_with_internal_and_terminal_asr_matches_reference(self):
        rng = np.random.default_rng(42)
        phase = rng.integers(0, 3, size=(10, 8, 8))
        phase[0, 0, 0] = 1
        phase[-1, 0, 0] = 2
        sigmas = np.array([1.0e-8, 2.0e-4, 2.0e-6])
        field = sigmas[phase]
        voxel_cm = 1.0e-6

        ref_eff, ref_in, ref_out = conductivity(
            field, 0, phase=phase, voxel_cm=voxel_cm, return_flux=True,
            terminal_asr=(0.1 * (phase[0] == 1), 0.05), interface_pairs_asr={(1, 2): 0.1},
            linear_solver=solve_voltage,
        )
        got_eff, got_in, got_out = solve_conduction_3d_torch(
            field, 0, phase_np=phase, voxel_cm=voxel_cm, return_flux=True,
            terminal_asr=(0.1 * (phase[0] == 1), 0.05), interface_pairs_asr={(1, 2): 0.1},
            device="cpu",
        )
        self.assertAlmostEqual(got_eff, ref_eff, delta=abs(ref_eff) * 1e-10)
        np.testing.assert_allclose(got_in, ref_in, rtol=1e-9, atol=1e-14)
        np.testing.assert_allclose(got_out, ref_out, rtol=1e-9, atol=1e-14)

    def test_periodic_brick_elasticity_matches_reference_homogenize(self):
        rng = np.random.default_rng(7)
        labels = rng.integers(0, 2, size=(6, 6, 6))
        tensors = np.array([stiffness(67.76, 47.02), stiffness(75.0, 42.0)])
        ref_cij, ref_stress = homogenize(labels, tensors, macroscopic_stress=np.array([0, 0, 1.0, 0, 0.5, 0]))
        got = homogenize_elasticity_3d_torch(
            labels, tensors, macroscopic_stresses_np=[np.array([0, 0, 1.0, 0, 0.5, 0])], device="cpu"
        )
        np.testing.assert_allclose(np.asarray(got["Cij_GPa"]), ref_cij, rtol=1e-9, atol=1e-8)

    def test_interfacial_debonding_tractions_exact_laminate_and_3d_pillar(self):
        # 1. Exact analytical traction continuity on a horizontal z-laminate:
        # Under macroscopic [sxx=0, syy=0, szz=1.2, syz=0.3, sxz=-0.4, sxy=0] GPa,
        # every z-interface MUST have exact normal peel = 1.2 GPa and shear = hypot(-0.4, 0.3) = 0.5 GPa!
        lam = np.zeros((6, 4, 4), dtype=np.int64)
        lam[3:, :, :] = 1
        tensors = np.array([stiffness(67.76, 47.02), stiffness(110.0, 65.0)])
        load = np.array([0.0, 0.0, 1.2, 0.3, -0.4, 0.0])
        res = homogenize_elasticity_3d_torch(
            lam, tensors, macroscopic_stresses_np=[load], include_interfacial_tractions=True, device="numpy"
        )
        pair01 = res["load_cases"][0]["interfacial_debonding"]["heterophase_pairs"]["0_1"]
        self.assertEqual(pair01["face_count"], 16)
        self.assertAlmostEqual(pair01["peel_tension_p95_GPa"], 1.2, places=8)
        self.assertAlmostEqual(pair01["peel_tension_max_GPa"], 1.2, places=8)
        self.assertAlmostEqual(pair01["shear_traction_p95_GPa"], 0.5, places=8)
        self.assertAlmostEqual(pair01["mixed_mode_traction_p95_GPa"], 1.3, places=8)

        # 2. 3D vertical pillar under biaxial lateral tension [1.0, 1.0, 0, 0, 0, 0] GPa develops positive peel tension
        pil = np.zeros((6, 6, 6), dtype=np.int64)
        pil[:, 2:4, 2:4] = 1
        res_pil = homogenize_elasticity_3d_torch(
            pil, tensors, macroscopic_stresses_np=[np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0])],
            include_interfacial_tractions=True, device="numpy",
        )
        wall01 = res_pil["load_cases"][0]["interfacial_debonding"]["heterophase_pairs"]["0_1"]
        self.assertEqual(wall01["face_count"], 48)
        self.assertGreater(wall01["peel_tension_p95_GPa"], 0.8)


if __name__ == "__main__":
    unittest.main()
