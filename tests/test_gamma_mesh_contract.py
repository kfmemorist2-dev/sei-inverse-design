import unittest
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from gamma_mesh_contract import unshifted_gamma_mesh

class GammaMeshTests(unittest.TestCase):
    def test_omitted_shift_and_explicit_zero_are_same_mesh(self):
        text='Automatic kpoint scheme\n0\nGamma\n8 7 4\n'
        self.assertEqual(unshifted_gamma_mesh(text),[8,7,4])
        self.assertEqual(unshifted_gamma_mesh(text+'0 0 0\n'),[8,7,4])
    def test_shifted_or_nonfinite_offset_cannot_sneak_through_default(self):
        text='grid\n0\nGamma\n8 7 4\n'
        for shift in ['.5 0 0','nan 0 0','0 0']:
            with self.assertRaises(ValueError):unshifted_gamma_mesh(text+shift)
    def test_explicit_points_or_incomplete_noninteger_grid_rejected(self):
        for text in ['grid\n1\nGamma\n8 7 4','grid\n0\nGamma\n8 7','grid\n0\nGamma\n8.5 7 4']:
            with self.assertRaises(ValueError):unshifted_gamma_mesh(text)
