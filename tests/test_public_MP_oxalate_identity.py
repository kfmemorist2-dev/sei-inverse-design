import sys,json,copy,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from import_MP_public_OPTIMADE import checked_OPTIMADE_structure
from crystal_anion_contract import screen_oxalate_motif

ROOT=Path(__file__).resolve().parents[1]


class ActualMPOxalateIdentityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.entries={row['id']:row for row in json.loads((ROOT/'inputs/crystal_catalog/materials_project_OPTIMADE/Li2C2O4/response.json').read_text())['data']}

    def test_actual_sixteen_atom_source_has_oxalate_dimer_geometry(self):
        structure=checked_OPTIMADE_structure(self.entries['mp-1190287']);result=screen_oxalate_motif(structure)
        self.assertEqual(len(structure),16);self.assertTrue(result['geometric_motif_passed'])
        self.assertTrue(all(x==1 for x in result['C_C_degree']))

    def test_same_composition_source_without_dimers_cannot_be_oxalate_label(self):
        structure=checked_OPTIMADE_structure(self.entries['mp-1180803']);result=screen_oxalate_motif(structure)
        self.assertEqual(len(structure),72);self.assertFalse(result['geometric_motif_passed'])
        self.assertTrue(all(x==0 for x in result['C_C_degree']))

    def test_partial_sites_are_rejected_before_adapter_can_fill_them(self):
        entry=copy.deepcopy(self.entries['mp-1190287']);entry['attributes']['species'][0]['concentration']=[.5]
        with self.assertRaises(ValueError):checked_OPTIMADE_structure(entry)


if __name__=='__main__':unittest.main()
