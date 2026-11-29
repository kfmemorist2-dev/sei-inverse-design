import sys
from pathlib import Path
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from softmode_curvature_contract import centered_curvature,assess_curvature_precision

def rows(k=-.25,offset=0.):
    return [dict(amplitude_A=a,energy_eV=offset+.5*k*a*a,projected_force_eV_A=-k*a) for a in [-.03,0.,.03]]

class SoftmodePrecisionTests(unittest.TestCase):
    def test_constant_energy_offsets_cancel_and_force_sign_is_independent(self):
        a=centered_curvature(rows(offset=-200),.03,2e-6)
        self.assertTrue(a['negative_direction_corroborated']);self.assertAlmostEqual(a['energy_curvature_eV_A2'],-.25,places=8)
        bad=rows()
        for r in bad:r['projected_force_eV_A']*=-1
        self.assertFalse(centered_curvature(bad,.03,2e-6)['negative_direction_corroborated'])
    def test_joint_setting_and_curvature_precision_are_required(self):
        metadata=dict(source_amplitude_A=.03,energy_odd_component_limit_eV=2e-6,curvature_relative_limit=.1,
            curvature_absolute_limit_eV_A2=.02,reference_energy_curvature_eV_A2=-.25,reference_force_curvature_eV_A2=-.25)
        scans={key:rows(offset=i*10) for i,key in enumerate(['reference','cutoff','kfine','joint'])}
        self.assertTrue(assess_curvature_precision(scans,metadata)['precision_curvature_accepted'])
        scans['joint']=rows(k=.05)
        self.assertFalse(assess_curvature_precision(scans,metadata)['precision_curvature_accepted'])
        del scans['joint']
        with self.assertRaises(ValueError):assess_curvature_precision(scans,metadata)
