import sys
from pathlib import Path
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from crystal_migration_ingest import checked_barriers, require_complete_controls


class PathBarrierTests(unittest.TestCase):
    def test_reverse_barrier_uses_its_own_endpoint(self):
        self.assertEqual(checked_barriers([-10,-8,-9]),(2,1))

    def test_endpoint_maximum_is_retained(self):
        self.assertEqual(checked_barriers([-10,-11,-12]),(0,2))

    def test_invalid_path_cannot_create_a_barrier(self):
        for values in [[0,1],[0,float('nan'),1],[[0,1,2]],[]]:
            with self.subTest(values=values):
                with self.assertRaises(ValueError):checked_barriers(values)


class FrozenControlAdmissionTests(unittest.TestCase):
    def test_partial_calls_cannot_admit_numerical_convergence(self):
        with self.assertRaises(ValueError):
            require_complete_controls(dict(all_expected_calls_closed=False,
                frozen_geometry_energy_sensitivity_accepted=True))

    def test_closed_calls_with_failed_precision_cannot_admit_convergence(self):
        with self.assertRaises(ValueError):
            require_complete_controls(dict(all_expected_calls_closed=True,
                frozen_geometry_energy_sensitivity_accepted=False))


if __name__=='__main__':unittest.main()
