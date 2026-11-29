import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from neb_profile_contract import classify_sampled_profile


class SampledProfileTests(unittest.TestCase):
    def test_downhill_sampled_chain_does_not_prove_zero_activation(self):
        result=classify_sampled_profile([-10,-10.1,-11])
        self.assertEqual(result['finite_sampled_chain_forward_energy_span_eV'],0)
        self.assertTrue(result['endpoint_is_a_highest_sample'])
        self.assertFalse(result['positive_interior_energy_maximum_resolved'])
        self.assertFalse(result['zero_activation_energy_proven'])

    def test_interior_maximum_does_not_prove_a_hessian_or_basins(self):
        result=classify_sampled_profile([-10,-9,-10.2])
        self.assertTrue(result['positive_interior_energy_maximum_resolved'])
        self.assertFalse(result['endpoint_local_minima_proven'])
        self.assertFalse(result['transition_state_Hessian_verified'])

    def test_unresolved_peak_and_invalid_profiles(self):
        self.assertFalse(classify_sampled_profile([-10,-10+1e-8,-10])['positive_interior_energy_maximum_resolved'])
        for values in [[1,2],[1,float('nan'),2]]:
            with self.assertRaises(ValueError):classify_sampled_profile(values)


if __name__=='__main__':unittest.main()
