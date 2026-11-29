from pathlib import Path
import sys
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from finite_strain_DFT_contract import states,fit


class FiniteStrainPhysics(unittest.TestCase):
    def samples(self,nonconservative=False,quartic=False):
        # Independent constitutive ground truth W(e)=S0:e+1/2 e:C:e.
        # Push the material stress forward; the implementation must recover C.
        c=np.diag([140.,130.,120.,40.,35.,30.]);c[:3,:3]+=20*(1-np.eye(3))
        if nonconservative:c[0,1]+=3
        result=[];s0=np.array([[.02,.003,0],[.003,-.01,0],[0,0,.03]])
        for p in states():
            e=np.asarray(p['Green_Lagrange_strain']);f=np.asarray(p['deformation_gradient'])
            engineering=np.array([e[0,0],e[1,1],e[2,2],2*e[1,2],2*e[0,2],2*e[0,1]])
            stress=c@engineering
            if quartic:stress+=1e6*engineering**3
            material=np.array([[stress[0],stress[5],stress[4]],[stress[5],stress[1],stress[3]],[stress[4],stress[3],stress[2]]])+s0
            sigma=f@material@f.T/np.linalg.det(f)
            result.append(dict(index=p['index'],deformation_gradient=f.tolist(),Cauchy_tensile_GPa=sigma.tolist(),max_force_eV_A=0.))
        return c,result

    def test_anisotropic_energy_with_prestress_recovers_material_tangent(self):
        c,rows=self.samples();r=fit(rows)
        self.assertTrue(r['accepted']);self.assertTrue(np.allclose(r['C_raw_GPa'],c,atol=1e-8))

    def test_missing_strain_cannot_emit_an_accepted_tensor(self):
        _,rows=self.samples()
        with self.assertRaises(ValueError):fit(rows[:-1])

    def test_unrelaxed_ions_reject_even_an_exact_stress_fit(self):
        _,rows=self.samples();rows[0]['max_force_eV_A']=.02
        self.assertFalse(fit(rows)['accepted']);self.assertIsNone(fit(rows)['properties'])

    def test_symmetrizing_does_not_hide_nonconservative_response(self):
        _,rows=self.samples(nonconservative=True);r=fit(rows)
        self.assertFalse(r['accepted']);self.assertGreater(r['maximum_asymmetry_GPa'],2)

    def test_large_anharmonic_range_response_is_not_linear_elasticity(self):
        _,rows=self.samples(quartic=True)
        self.assertFalse(fit(rows)['accepted'])


if __name__=='__main__':unittest.main()
