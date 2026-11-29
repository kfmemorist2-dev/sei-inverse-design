from pathlib import Path
import sys
import unittest
import xml.etree.ElementTree as ET

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from run_AgF_hybrid_check import band_edges


class ElectronicProbeTests(unittest.TestCase):
    def test_band_overlap_is_retained_instead_of_clamped_to_gap(self):
        root=ET.fromstring('<modeling><parameters><i name="NELECT">2</i></parameters>'
            '<calculation><eigenvalues><array><set><set>'
            '<set><r>1 2</r><r>2 0</r></set>'
            '<set><r>3 2</r><r>2.5 0</r></set>'
            '</set></set></array></eigenvalues></calculation></modeling>')
        self.assertEqual(band_edges(root)['integer_filling_indirect_gap_eV'],-1)
        root.find("parameters/i").text='3'
        with self.assertRaisesRegex(ValueError,'even nonspin'):
            band_edges(root)


if __name__=='__main__':unittest.main()
