from pathlib import Path
import sys
import unittest
import numpy as np
from pymatgen.core import Structure,Lattice
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from audit_paper_interface_polarity import invert_components


class ComponentPolarity(unittest.TestCase):
    def test_neutral_component_dipole_reverses_without_changing_cell_or_species(self):
        s=Structure(Lattice.orthorhombic(5,6,30),['Li','F','Ag','S','Ag'],
            [[.1,.1,.1],[.2,.2,.2],[.3,.3,.4],[.4,.4,.5],[.5,.5,.6]],
            site_properties={'interface_label':['substrate']*2+['film']*3})
        flipped=invert_components(s,['substrate']);q=np.array([1,-1])
        self.assertAlmostEqual(float(q@flipped.cart_coords[:2,2]),-float(q@s.cart_coords[:2,2]))
        self.assertTrue(np.allclose(s.lattice.matrix,flipped.lattice.matrix))
        self.assertTrue(np.allclose(s.cart_coords[2:],flipped.cart_coords[2:]))
        self.assertEqual(s.composition,flipped.composition)


if __name__=='__main__':unittest.main()
