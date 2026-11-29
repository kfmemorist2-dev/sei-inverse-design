import sys,unittest
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from audit_defect_path_symmetry import mesh_preserved,transform_chain,rotation_group,select_rotation_generators


class ActualDefectSymmetryTests(unittest.TestCase):
    def test_anisotropic_k_grid_cannot_inherit_all_cubic_rotations(self):
        swap=np.array([[0,1,0],[1,0,0],[0,0,1]])
        self.assertTrue(mesh_preserved(swap,[3,3,4]))
        self.assertFalse(mesh_preserved(swap,[3,4,4]))

    def test_permuted_continuous_path_keeps_winding_without_quantum_labels(self):
        initial=Atoms('Li2',scaled_positions=[[0,0,0],[.5,0,0]],cell=np.eye(3)*4,pbc=True)
        final=initial.copy();final.positions[1,0]+=.4
        initial.calc=SinglePointCalculator(initial,energy=-1,forces=np.zeros((2,3)))
        initial.info['energy']=-1
        mapped=transform_chain([initial,final],np.eye(3),np.array([.5,0,0]),[1,0])
        np.testing.assert_allclose(mapped[0].positions,initial.positions)
        self.assertAlmostEqual(mapped[1].positions[0,0]-mapped[0].positions[0,0],.4)
        self.assertTrue(all(frame.calc is None and 'energy' not in frame.info for frame in mapped))
        self.assertEqual(initial.get_potential_energy(),-1)

    def test_generators_cover_the_full_cubic_point_group(self):
        c4=np.array([[0,-1,0],[1,0,0],[0,0,1]])
        inverted_c3=-np.array([[0,0,1],[1,0,0],[0,1,0]])
        group=rotation_group([c4,inverted_c3]);self.assertEqual(len(group),48)
        operators=[dict(fractional_rotation=np.array(key).reshape(3,3).tolist()) for key in sorted(group)]
        chosen,order=select_rotation_generators(operators)
        self.assertEqual(order,48);self.assertEqual(len(chosen),2)


if __name__=='__main__':unittest.main()
