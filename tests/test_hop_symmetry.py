from pathlib import Path
import sys
import unittest
from pymatgen.core import Structure,Lattice
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from reduce_Li_hop_symmetry import reduce_edges
from build_Li_hop_networks import connectivity


class HopSymmetry(unittest.TestCase):
    def test_cubic_representative_must_expand_before_percolation(self):
        s=Structure(Lattice.cubic(3),['Li'],[[0,0,0]])
        edges=[(0,0,(-1,0,0)),(0,0,(0,-1,0)),(0,0,(0,0,-1))]
        groups,_=reduce_edges(s,edges)
        self.assertEqual(len(groups),1)
        self.assertEqual(connectivity([0],[groups[0][0]])['components'][0]['periodic_translation_rank'],1)
        self.assertTrue(connectivity([0],groups[0])['single_connected_3D_network'])

    def test_orthorhombic_directions_not_merged(self):
        s=Structure(Lattice.orthorhombic(3,4,5),['Li'],[[0,0,0]])
        groups,_=reduce_edges(s,[(0,0,(-1,0,0)),(0,0,(0,-1,0)),(0,0,(0,0,-1))])
        self.assertEqual(len(groups),3)


if __name__=='__main__':unittest.main()
