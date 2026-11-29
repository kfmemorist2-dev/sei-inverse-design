import unittest
import numpy as np
from sei import cauchy_to_second_piola


class PrestressedElasticTests(unittest.TestCase):
    def test_conservative_energy_recovers_symmetric_material_tangent(self):
        # W(E)=S0:E+lambda/2 tr(E)^2+mu E:E. Nonzero anisotropic S0
        # makes raw Cauchy tangents asymmetric although W is conservative.
        material=np.zeros((6,6));raw=np.zeros((6,6));delta=.005
        order=([0,1,2,1,0,0],[0,1,2,2,2,1])
        prestress=np.diag([1.,2.,3.]);lam=30.;mu=20.
        for j in range(6):
            values=[];uncorrected=[]
            for sign in [-1,1]:
                eps=np.zeros((3,3))
                if j<3:eps[j,j]=sign*delta
                else:
                    a,b=[(1,2),(0,2),(0,1)][j-3];eps[a,b]=eps[b,a]=sign*delta/2
                f=np.eye(3)+eps;green=(f.T@f-np.eye(3))/2
                s=prestress+lam*np.trace(green)*np.eye(3)+2*mu*green
                sigma=f@s@f.T/np.linalg.det(f)
                values.append(cauchy_to_second_piola(sigma,f)[order]);uncorrected.append(sigma[order])
            material[:,j]=(values[1]-values[0])/(2*delta);raw[:,j]=(uncorrected[1]-uncorrected[0])/(2*delta)
        expected=np.diag([70.,70.,70.,20.,20.,20.]);expected[:3,:3]+=30.*(1-np.eye(3))
        self.assertTrue(np.allclose(material,expected,atol=1e-8))
        self.assertGreater(np.abs(raw-raw.T).max(),1.)

if __name__=='__main__':unittest.main()
