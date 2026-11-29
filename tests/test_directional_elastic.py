import unittest
import numpy as np
from sei import directional_young

class DirectionalElasticPhysics(unittest.TestCase):
    def test_isotropic_modulus_is_rotation_invariant(self):
        bulk,shear=100.,40.;lam=bulk-2*shear/3
        c=np.zeros((6,6));c[:3,:3]=lam
        for i in range(3):c[i,i]+=2*shear
        for i in range(3,6):c[i,i]=shear
        expected=9*bulk*shear/(3*bulk+shear)
        for direction in [[1,0,0],[0,0,1],[1,1,0],[1,2,3]]:
            self.assertAlmostEqual(directional_young(c,direction),expected,places=10)

    def test_orthotropic_uniaxial_limits(self):
        c=np.diag([100.,80.,50.,20.,30.,40.])
        for i,expected in enumerate([100.,80.,50.]):
            self.assertAlmostEqual(directional_young(c,np.eye(3)[i]),expected)

if __name__=='__main__':unittest.main()
