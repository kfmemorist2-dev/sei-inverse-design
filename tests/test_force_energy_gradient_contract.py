"""Physical sign, units, free-energy semantics and rejection checks, not DFT data."""
from pathlib import Path
import sys,unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from force_energy_gradient_contract import diagnose

def fixture():
    points={}
    for x in [-.002,-.001,0.,.001,.002]:
        energy=-8.+.02532*x+.7*x*x+200*x**3+500*x**4
        force=-(.02532+1.4*x+600*x*x+2000*x**3)
        points[x]=dict(free_energy_eV=energy,energy_eV=energy+.003*x,
                       forces_eV_A=[[force,0.,0.],[-force,0.,0.]])
    return points

class ForceEnergyTests(unittest.TestCase):
    def test_nonzero_quartic_force_and_free_energy_semantics(self):
        result=diagnose(fixture())
        self.assertTrue(result['sampled_local_consistency_passed'])
        self.assertAlmostEqual(result['free_energy_Richardson_force_eV_A'],-.02532,places=10)
        self.assertFalse(result['CPU_GPU_parity_gate_overridden'])

    def test_wrong_sign_force_is_rejected(self):
        points=fixture();points[0.]['forces_eV_A'][0][0]*=-1
        self.assertFalse(diagnose(points)['sampled_local_consistency_passed'])

    def test_E0_cannot_replace_force_conjugate_free_energy(self):
        points=fixture()
        for row in points.values():row['free_energy_eV']=row['energy_eV']
        self.assertFalse(diagnose(points)['sampled_local_consistency_passed'])

    def test_missing_or_nonfinite_points_rejected(self):
        points=fixture();del points[-.002]
        with self.assertRaises(ValueError):diagnose(points)
        points=fixture();points[.001]['free_energy_eV']=float('nan')
        with self.assertRaises(ValueError):diagnose(points)

if __name__=='__main__':unittest.main()
