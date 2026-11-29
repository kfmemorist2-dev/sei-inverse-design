import sys
from pathlib import Path
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from crystal_level1_contract import gamma_mesh,static_difference,require_GPU_environment


class Level1Tests(unittest.TestCase):
    def test_mesh_includes_2pi_and_refines(self):
        cell=[[4,0,0],[0,4,0],[0,0,8]]
        self.assertEqual(gamma_mesh(cell,.2),[8,8,4])
        self.assertEqual(gamma_mesh(cell,.1),[16,16,8])
        with self.assertRaises(ValueError):gamma_mesh(cell,0)

    def test_energy_per_atom_and_stress_are_both_required(self):
        a=dict(energy_eV=0,stress_GPa=[[0]*3]*3)
        b=dict(energy_eV=.0015,stress_GPa=[[0]*3]*3)
        self.assertTrue(static_difference(a,b,2)['accepted'])
        b['stress_GPa']=[[.051,0,0],[0,0,0],[0,0,0]]
        self.assertFalse(static_difference(a,b,2)['accepted'])
        b['energy_eV']=float('nan')
        with self.assertRaises(ValueError):static_difference(a,b,2)

    def test_missing_gpu_allocation_never_falls_back(self):
        require_GPU_environment(dict(SLURM_JOB_ID='1',CUDA_VISIBLE_DEVICES='0',SEI_VASP_GPU_APPROVAL='approved.json'))
        with self.assertRaises(RuntimeError):require_GPU_environment(dict(SLURM_JOB_ID='1'))
