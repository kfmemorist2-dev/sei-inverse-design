import sys
from pathlib import Path
import unittest
import xml.etree.ElementTree as ET
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from crystal_electronic_ingest import checked_sampled_edges


class SampledParentElectronicTests(unittest.TestCase):
    def frame(self):
        return ET.fromstring('''<modeling><parameters>
          <i name="NELECT">2</i><i name="ISPIN">1</i><i name="GGA">PE</i>
          <i name="LSORBIT">F</i><i name="LNONCOLLINEAR">F</i><i name="LHFCALC">F</i>
          </parameters><kpoints><varray name="weights"><v>0.50000000</v><v>0.50000000</v></varray></kpoints>
          <calculation><eigenvalues><array><set><set>
          <set><r>1 2</r><r>2 0</r></set><set><r>3 2</r><r>2.5 0</r></set>
          </set></set></array></eigenvalues></calculation></modeling>''')

    def test_band_overlap_preserved(self):
        self.assertEqual(checked_sampled_edges(self.frame())['integer_filling_indirect_gap_eV'],-1)

    def test_spin_soc_hybrid_and_missing_metadata_rejected(self):
        for name,value in [('ISPIN','2'),('LSORBIT','T'),('LNONCOLLINEAR','T'),('LHFCALC','T'),('GGA','PS')]:
            with self.subTest(name=name):
                root=self.frame();root.find("parameters/i[@name='"+name+"']").text=value
                with self.assertRaises(ValueError):checked_sampled_edges(root)
        root=self.frame();root.find('parameters').remove(root.find("parameters/i[@name='ISPIN']"))
        with self.assertRaises(ValueError):checked_sampled_edges(root)

    def test_odd_electrons_nonfinite_and_wrong_k_weights_rejected(self):
        for value in ['3','nan','0']:
            root=self.frame();root.find("parameters/i[@name='NELECT']").text=value
            with self.assertRaises(ValueError):checked_sampled_edges(root)
        root=self.frame();root.find('calculation/eigenvalues/array/set/set/set/r').text='nan 2'
        with self.assertRaises(ValueError):checked_sampled_edges(root)
        root=self.frame();root.find("kpoints/varray/v").text='0.40000000'
        with self.assertRaises(ValueError):checked_sampled_edges(root)


if __name__=='__main__':unittest.main()
