import unittest
import numpy as np
from transport_analysis import analyze_li_transport, nernst_einstein


class TransportPhysics(unittest.TestCase):
    def test_unit_conversion_and_charge_square(self):
        result=nernst_einstein(1e-10,300,1e28)
        self.assertAlmostEqual(result['conductivity_NE_S_cm'],0.06197495927725704,places=12)
        self.assertAlmostEqual(nernst_einstein(1e-10,300,1e28,2)['conductivity_NE_S_cm'],4*result['conductivity_NE_S_cm'])

    def test_collective_cross_terms_and_framework_drift(self):
        rng=np.random.default_rng(81693)
        walk=np.cumsum(rng.normal(size=(1000,3)),axis=0)
        together=np.stack([walk,walk],axis=1)
        opposite=np.stack([walk,-walk],axis=1)
        drift=np.arange(1000)[:,None]*np.array([[0.2,0.1,-0.3]])
        kwargs=dict(frame_interval_fs=2,temperature_K=700,volume_A3=1000,fit_window_fs=(10,200))
        a=analyze_li_transport(together,**kwargs)
        b=analyze_li_transport(opposite,**kwargs)
        c=analyze_li_transport(together+drift[:,None,:],framework_displacement_A=drift,**kwargs)
        self.assertAlmostEqual(a['f'],2)
        self.assertAlmostEqual(b['D_collective_Li_m2_s'],0)
        self.assertAlmostEqual(a['D_self_m2_s'],c['D_self_m2_s'])
        self.assertFalse(a['production_transport_admitted'])

    def test_bad_physical_inputs_rejected(self):
        with self.assertRaises(ValueError):nernst_einstein(-1,300,1e28)
        with self.assertRaises(ValueError):analyze_li_transport(np.zeros((20,1,3)),1,300,100,(1,3))

    def test_anisotropic_tensor_rotation_and_collective_cancellation(self):
        rng=np.random.default_rng(15893)
        walk=np.cumsum(rng.normal(size=900))
        direction=np.array([1.,2.,-1.]);direction/=np.linalg.norm(direction)
        one=walk[:,None]*direction
        kwargs=dict(frame_interval_fs=2,temperature_K=700,volume_A3=2000,fit_window_fs=(12,180))
        parallel=analyze_li_transport(np.stack([one,one],axis=1),**kwargs)
        tensor=np.array(parallel['D_self_tensor_m2_s'])
        eigenvalues=np.linalg.eigvalsh(tensor)
        self.assertGreater(eigenvalues[-1],0)
        np.testing.assert_allclose(tensor/eigenvalues[-1],np.outer(direction,direction),atol=1e-12)
        self.assertAlmostEqual(np.trace(tensor)/3,parallel['D_self_m2_s'],places=15)
        np.testing.assert_allclose(parallel['D_collective_Li_tensor_m2_s'],2*tensor,atol=1e-15)
        opposite=analyze_li_transport(np.stack([one,-one],axis=1),**kwargs)
        np.testing.assert_allclose(opposite['conductivity_collective_Li_tensor_S_cm'],0,atol=1e-15)
        # Rotating a physical trajectory rotates both indices of D.
        rotation=np.array([[0.,1.,0.],[-1.,0.,0.],[0.,0.,1.]])
        rotated=analyze_li_transport(np.stack([one@rotation.T,one@rotation.T],axis=1),**kwargs)
        np.testing.assert_allclose(rotated['D_self_tensor_m2_s'],rotation@tensor@rotation.T,atol=1e-15)

    def test_directional_axis_order_and_tensor_conductivity_units(self):
        rng=np.random.default_rng(2017)
        xyz=np.cumsum(rng.normal(size=(500,4,3)),axis=0)
        kwargs=dict(frame_interval_fs=1,temperature_K=400,volume_A3=800,fit_window_fs=(10,100))
        full=analyze_li_transport(xyz,**kwargs)
        selected=analyze_li_transport(xyz,axes=(2,0),**kwargs)
        tensor=np.asarray(full['D_self_tensor_m2_s'])
        np.testing.assert_allclose(selected['D_self_tensor_m2_s'],tensor[np.ix_([2,0],[2,0])],atol=1e-15)
        self.assertAlmostEqual(np.trace(full['conductivity_NE_tensor_S_cm'])/3,full['conductivity_NE_S_cm'],places=12)
        self.assertFalse(selected['production_transport_admitted'])


if __name__=='__main__':unittest.main()
