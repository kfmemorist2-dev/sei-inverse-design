import sys,unittest
from pathlib import Path
import numpy as np
from ase import Atoms
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from audit_LiF_symmetry_generator_outputs import compare_transformed,verify_query_geometry,gpu_activity


class SymmetryQuantumGateTests(unittest.TestCase):
    def reference(self):
        return dict(energy_eV=-10,forces_eV_A=[[1,0,0],[0,2,0]],cell_A=(np.eye(3)*4).tolist(),positions_A=[[0,0,0],[2,0,0]],symbols=['Li','F'])

    def operator(self):
        return dict(fractional_rotation=np.diag([-1,1,1]).tolist(),fractional_translation=[0,0,0],site_permutation=[0,1])

    def test_identical_force_norm_with_wrong_direction_fails(self):
        ref=self.reference();op=self.operator()
        passed=compare_transformed(-10,[[-1,0,0],[0,2,0]],ref,op,.001,.0001)
        failed=compare_transformed(-10,ref['forces_eV_A'],ref,op,.001,.0001)
        self.assertTrue(passed['actual_energy_force_parity_accepted']);self.assertFalse(failed['actual_energy_force_parity_accepted'])
        self.assertEqual(failed['max_force_component_difference_eV_A'],2)

    def test_energy_gate_is_absolute_not_per_atom(self):
        result=compare_transformed(-9.9985,[[-1,0,0],[0,2,0]],self.reference(),self.operator(),.001,.0001)
        self.assertFalse(result['actual_energy_force_parity_accepted'])

    def test_nonfinite_and_invalid_permutation_rejected(self):
        with self.assertRaises(ValueError):compare_transformed(-10,[[float('nan'),0,0],[0,2,0]],self.reference(),self.operator(),.001,.0001)
        op=self.operator();op['site_permutation']=[0,0]
        with self.assertRaises(ValueError):compare_transformed(-10,[[-1,0,0],[0,2,0]],self.reference(),op,.001,.0001)

    def test_periodic_reference_geometry_and_species_are_required(self):
        atoms=Atoms('LiF',positions=[[0,0,0],[2,0,0]],cell=np.eye(3)*4,pbc=True)
        self.assertLess(verify_query_geometry(atoms,self.reference(),self.operator()),1e-12)
        atoms.positions[1,1]=.01
        with self.assertRaises(ValueError):verify_query_geometry(atoms,self.reference(),self.operator())

    def test_gpu_memory_without_activity_is_insufficient(self):
        with self.assertRaises(ValueError):gpu_activity([dict(sample='GPU-fixture, 2048, 0, 50')],'GPU-fixture')
        with self.assertRaises(ValueError):gpu_activity([dict(sample='GPU-other, 2048, 99, 50')],'GPU-fixture')

    def test_gpu_evidence_requires_matching_uuid_and_finite_activity(self):
        result=gpu_activity([dict(sample='GPU-fixture, 2048, 99, 50')],'GPU-fixture')
        self.assertEqual(result['active_samples'],1)
        with self.assertRaises(ValueError):gpu_activity([dict(sample='GPU-fixture, nan, 99, 50')],'GPU-fixture')


if __name__=='__main__':unittest.main()
