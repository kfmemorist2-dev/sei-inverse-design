import sys
from pathlib import Path
import tempfile
import unittest
from pymatgen.core import Lattice,Structure
from pymatgen.io.cif import CifWriter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from build_sei_crystal_database import normalize,SCHEMA,source_conditions
import sqlite3


class CrystalLevel0Tests(unittest.TestCase):
    def run_structure(self,structure,formula):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'input.cif';CifWriter(structure).write_file(path)
            return normalize(path,formula)

    def test_oxidation_labels_do_not_change_elemental_formula(self):
        s=Structure(Lattice.cubic(4),['Li+','F-'],[[0,0,0],[.5,.5,.5]])
        report,normalized=self.run_structure(s,'LiF')
        self.assertEqual(report['status'],'ordered_level0_only')
        self.assertEqual(normalized.composition.element_composition.reduced_formula,'LiF')
        self.assertIn('Li+',report['source_decorated_composition'])

    def test_missing_hydrogen_is_not_silently_invented(self):
        s=Structure(Lattice.cubic(4),['Li','O'],[[0,0,0],[.5,.5,.5]])
        with self.assertRaisesRegex(ValueError,'elemental composition'):
            self.run_structure(s,'LiOH')

    def test_partial_occupancy_is_not_filled(self):
        s=Structure(Lattice.cubic(4),[{'Li':.9},'F'],[[0,0,0],[.5,.5,.5]])
        report,normalized=self.run_structure(s,'LiF')
        self.assertEqual(report['status'],'quarantined_partial_occupancy')
        self.assertIsNone(normalized)

    def test_evidence_cannot_be_promoted_to_ranking_by_import(self):
        c=sqlite3.connect(':memory:');c.executescript(SCHEMA)
        with self.assertRaises(sqlite3.IntegrityError):
            c.execute('INSERT INTO existing_evidence VALUES(?,?,?,?,?,?,?,?)',('x',None,'f','p','s','{}','unreviewed',1))
        c.close()

    def test_high_pressure_title_is_not_lost_when_pressure_tag_missing(self):
        report=source_conditions({'_publ_section_title':'High-pressure forms; P = 5.2 GPa and T = 723 K'})
        self.assertTrue(report['nonambient_text_requires_review'])
        self.assertFalse(report['ambient_conditions_verified'])
        self.assertFalse(source_conditions({})['ambient_conditions_verified'])
