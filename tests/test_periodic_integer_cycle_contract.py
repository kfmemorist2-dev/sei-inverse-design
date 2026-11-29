from pathlib import Path
import sys,unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from periodic_graph_contract import periodic_connectivity

class IntegerCycleContract(unittest.TestCase):
    def test_rank_three_subgroup_can_split_into_eight_infinite_components(self):
        result=periodic_connectivity([0],[(0,0,(2,0,0)),(0,0,(0,2,0)),(0,0,(0,0,2))])
        self.assertEqual(result['components'][0]['periodic_translation_rank'],3)
        self.assertEqual(result['components'][0]['translation_subgroup_index_in_Z3'],8)
        self.assertFalse(result['single_connected_3D_network'])
    def test_integer_combinations_can_generate_unit_translations(self):
        result=periodic_connectivity([0],[(0,0,(2,0,0)),(0,0,(3,0,0)),(0,0,(0,1,0)),(0,0,(0,0,1))])
        self.assertEqual(result['components'][0]['translation_subgroup_index_in_Z3'],1)
        self.assertTrue(result['single_connected_3D_network'])
    def test_boundary_crossing_dimer_has_no_translating_cycle(self):
        result=periodic_connectivity([0,1],[(0,1,(1,1,1))])
        self.assertEqual(result['components'][0]['periodic_translation_rank'],0)
        self.assertFalse(result['single_connected_3D_network'])
    def test_witnesses_are_closed_and_sum_to_declared_cell_translation(self):
        result=periodic_connectivity([0,1],[(0,1,(0,0,0)),(0,1,(1,0,0))])
        for witness in result['components'][0]['periodic_cycle_witnesses']:
            cursor=witness['root'];total=[0,0,0]
            for hop in witness['directed_hops']:
                self.assertEqual(hop['source'],cursor);cursor=hop['target'];total=[a+b for a,b in zip(total,hop['image'])]
            self.assertEqual(cursor,witness['root']);self.assertEqual(total,witness['translation'])
    def test_noninteger_cell_offsets_are_rejected(self):
        with self.assertRaises(ValueError):periodic_connectivity([0],[(0,0,(.5,0,0))])

if __name__=='__main__':unittest.main()
