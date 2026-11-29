from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from audit_periodic_model_elastic_contract import audit_row


def elastic_fixture():
    c=np.zeros((6,6));c[:3,:3]=40.;np.fill_diagonal(c[:3,:3],100.);c[3:,3:]=np.eye(3)*30.
    samples=[]
    for magnitude in [.005,.01]:
        for component in range(6):
            for sign in [-1,1]:
                vector=np.zeros(6);vector[component]=sign*magnitude
                stress=c@vector;e=np.zeros((3,3));s=np.zeros((3,3))
                e[np.diag_indices(3)]=vector[:3];s[np.diag_indices(3)]=stress[:3]
                for k,(a,b) in enumerate([(1,2),(0,2),(0,1)],3):
                    e[a,b]=e[b,a]=vector[k]/2;s[a,b]=s[b,a]=stress[k]
                samples.append(dict(Green_Lagrange_strain=e.tolist(),second_Piola_stress_GPa=s.tolist(),
                    force_converged=True,max_force_eV_A=.0008))
    row=dict(phase='synthetic',accepted_model_elasticity=True,baseline_optimizer_converged=True,
        baseline_max_force_eV_A=.0009,baseline_Cauchy_stress_GPa=np.zeros((3,3)).tolist(),
        baseline_relaxed_cell_A=(np.eye(3)*10).tolist(),strain_samples=samples,
        C_raw_GPa=c.tolist(),C_half_range_raw_GPa=c.tolist())
    config=dict(fmax_eV_A=.001,baseline_stress_limit_GPa=.02,engineering_strains=[.005,.01],
        range_sensitivity_limit=.15,asymmetry_limit_GPa=.5)
    return row,config


class IndependentElasticContract(unittest.TestCase):
    def test_reconstruct_engineering_shear_and_check_actual_force(self):
        row,config=elastic_fixture();good=audit_row(row,config)
        self.assertTrue(good['strict_static_model_accepted'])
        np.testing.assert_allclose(good['C_reconstructed_GPa'],row['C_raw_GPa'],atol=1e-10)
        row['baseline_max_force_eV_A']=.00101
        bad=audit_row(row,config)
        self.assertFalse(bad['strict_static_model_accepted'])
        self.assertIn('physical_baseline_force',bad['diagnostic_reasons'])

    def test_incorrect_shear_factor_is_detected_from_raw_stress(self):
        row,config=elastic_fixture();row['C_raw_GPa'][3][3]*=2
        bad=audit_row(row,config)
        self.assertFalse(bad['strict_static_model_accepted'])
        self.assertIn('tensor_reconstruction_matches',bad['diagnostic_reasons'])


if __name__=='__main__':unittest.main()
