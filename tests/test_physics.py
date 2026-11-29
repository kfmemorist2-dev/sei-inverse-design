import unittest
import numpy as np
from sei import vrh, series_asr, pareto_mask

class PhysicsTests(unittest.TestCase):
    def test_isotropic_tensor(self):
        # Independent analytic reference: B=100, G=40; lambda=B-2G/3.
        b,g = 100,40
        c = np.zeros((6,6)); c[:3,:3] = b-2*g/3
        np.fill_diagonal(c[:3,:3],b+4*g/3)
        c[3:,3:] = np.eye(3)*g
        r = vrh(c)
        self.assertAlmostEqual(r['B_GPa'], b)
        self.assertAlmostEqual(r['G_GPa'], g)
        self.assertAlmostEqual(r['E_GPa'], 9*b*g/(3*b+g))
    def test_instability_rejected(self):
        with self.assertRaises(ValueError): vrh(-np.eye(6))
        with self.assertRaises(ValueError): vrh(np.full((6,6),np.nan))
    def test_asr_units(self):
        self.assertAlmostEqual(series_asr([20],[1e-8]),200)
        self.assertAlmostEqual(series_asr([20],[1e-6]),2)
        self.assertAlmostEqual(series_asr([10,10],[1e-6,1e-6],[3]),5)
    def test_missing_conductivity_rejected(self):
        for v in [0,-1,np.nan]:
            with self.assertRaises(ValueError): series_asr([20],[v])
    def test_pareto_missing_and_ties(self):
        a = [[1,2],[2,1],[1,2],[0,0],[np.nan,9]]
        self.assertEqual(pareto_mask(a,['min','max']).tolist(),[True,False,True,True,False])

if __name__ == '__main__': unittest.main()
