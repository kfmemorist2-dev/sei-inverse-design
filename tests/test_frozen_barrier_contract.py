from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from frozen_barrier_contract import summarize_pairs


class FrozenBarrierSemantics(unittest.TestCase):
    def setUp(self):
        self.specs=[dict(endpoint=s+'_'+g,setting=s,geometry=g) for s in ['reference','cut','kfine'] for g in ['initial','saddle']]
        self.rows={r['endpoint']:dict(energy_eV=-100+(.009 if r['geometry']=='saddle' else 0)) for r in self.specs}

    def test_missing_kpoint_pair_cannot_be_certified_from_cutoff_alone(self):
        del self.rows['kfine_saddle']
        r=summarize_pairs(self.rows,self.specs,.0005,.009)
        self.assertFalse(r['frozen_geometry_energy_sensitivity_accepted'])
        self.assertFalse(r['all_expected_calls_closed'])

    def test_small_barrier_uses_its_own_sub_meV_target(self):
        self.rows['kfine_saddle']['energy_eV']+=.0006
        r=summarize_pairs(self.rows,self.specs,.0005,.009)
        self.assertFalse(r['frozen_geometry_energy_sensitivity_accepted'])
        self.assertTrue(summarize_pairs(self.rows,self.specs,.01,.009)['frozen_geometry_energy_sensitivity_accepted'])

    def test_energy_zero_shift_leaves_barrier_diagnostics_invariant(self):
        a=summarize_pairs(self.rows,self.specs,.0005,.009)
        shifted={key:dict(energy_eV=row['energy_eV']+73) for key,row in self.rows.items()}
        b=summarize_pairs(shifted,self.specs,.0005,.009)
        self.assertAlmostEqual(a['reference_frozen_difference_eV'],b['reference_frozen_difference_eV'])
        self.assertFalse(b['reoptimized_NEB_at_stronger_settings'])

    def test_a_changed_fresh_reference_cannot_certify_the_original_path(self):
        for row in self.specs:
            if row['geometry']=='saddle':self.rows[row['endpoint']]['energy_eV']+=.002
        r=summarize_pairs(self.rows,self.specs,.0005,.009)
        self.assertTrue(all(check['accepted_frozen_difference'] for check in r['checks']))
        self.assertFalse(r['frozen_geometry_energy_sensitivity_accepted'])


if __name__=='__main__':unittest.main()
