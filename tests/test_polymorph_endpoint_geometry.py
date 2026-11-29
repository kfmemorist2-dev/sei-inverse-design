import unittest
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from polymorph_endpoint_geometry import shortest_translation,choose_diagonal_supercell

class EndpointGeometryTests(unittest.TestCase):
    def test_skew_shorter_translation_than_any_basis_vector(self):
        cell=np.array([[1.,0,0],[.9,.1,0],[0,0,2.]])
        self.assertAlmostEqual(shortest_translation(cell)['length_A'],np.sqrt(.02))
    def test_gamma_hop_cannot_be_resolved_by_one_short_b_axis(self):
        result=choose_diagonal_supercell(np.diag([4.9838185,6.148,10.563975]),3.08835)
        self.assertEqual(result['diagonal'],[2,2,1])
        self.assertGreater(result['shortest_translation']['length_A'],2*3.08835)
    def test_no_singular_or_unresolved_cell_admitted(self):
        with self.assertRaises(ValueError):shortest_translation(np.zeros((3,3)))
        with self.assertRaises(ValueError):choose_diagonal_supercell(np.eye(3),2,max_repeat=2)

if __name__=='__main__':unittest.main()
