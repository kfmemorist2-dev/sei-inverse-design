from pathlib import Path
import sys
import unittest
import numpy as np
from pymatgen.core import Structure,Lattice
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from prepare_paper_Ag2S_interfaces import restore_reference_basis


class MillerBasisBridge(unittest.TestCase):
    def test_fcc_primitive_100_is_not_conventional_100(self):
        conventional=Structure.from_spacegroup(225,Lattice.cubic(4),['Li','F'],[[0,0,0],[.5,.5,.5]])
        primitive=conventional.get_primitive_structure()
        restored,_=restore_reference_basis(conventional,primitive,primitive)
        a=conventional.lattice.reciprocal_lattice.matrix[0];b=restored.lattice.reciprocal_lattice.matrix[0]
        c=primitive.lattice.reciprocal_lattice.matrix[0]
        self.assertTrue(np.allclose(a/np.linalg.norm(a),b/np.linalg.norm(b)))
        self.assertFalse(np.allclose(a/np.linalg.norm(a),c/np.linalg.norm(c)))

    def test_unresolved_rotation_is_not_silently_accepted(self):
        reference=Structure(Lattice.cubic(4),['Li'],[[0,0,0]])
        angle=.2;rotation=np.array([[np.cos(angle),-np.sin(angle),0],[np.sin(angle),np.cos(angle),0],[0,0,1]])
        rotated=Structure(reference.lattice.matrix@rotation,['Li'],[[0,0,0]])
        with self.assertRaises(ValueError):restore_reference_basis(reference,rotated,rotated)

    def test_same_metric_and_composition_do_not_prove_atomic_correspondence(self):
        reference=Structure.from_spacegroup(225,Lattice.cubic(4),['Li','F'],[[0,0,0],[.5,.5,.5]])
        changed=reference.copy();changed.translate_sites([0],[.1,0,0],frac_coords=True)
        with self.assertRaises(ValueError):restore_reference_basis(reference,changed,changed)


if __name__=='__main__':unittest.main()
