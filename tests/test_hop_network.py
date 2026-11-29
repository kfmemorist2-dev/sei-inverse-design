from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from build_Li_hop_networks import connectivity


class PeriodicHopTopology(unittest.TestCase):
    def test_primitive_self_edges_carry_three_dimensional_transport(self):
        edges=[(0,0,(1,0,0)),(0,0,(0,1,0)),(0,0,(0,0,1))]
        self.assertTrue(connectivity([0],edges)['single_connected_3D_network'])
        self.assertEqual(connectivity([0],edges[:2])['components'][0]['periodic_translation_rank'],2)

    def test_long_bond_with_z_component_is_not_periodic_percolation(self):
        # A finite dimer crossing a cell boundary has no translating cycle.
        result=connectivity([0,1],[(0,1,(0,0,1))])
        self.assertEqual(result['components'][0]['periodic_translation_rank'],0)
        self.assertFalse(result['single_connected_3D_network'])


if __name__=='__main__':unittest.main()
