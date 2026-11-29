import sys
from pathlib import Path
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from validate_interface_snapshot import completed_calculations,electron_charge_from_xml

class PartialXMLTests(unittest.TestCase):
    def test_charged_vacancy_is_not_silently_neutral(self):
        header='''<modeling><parameters><i name="NELECT">94</i></parameters>
<atominfo><array name="atomtypes"><field>atomspertype</field><field>valence</field>
<set><rc><c>15</c><c>3</c></rc><rc><c>8</c><c>6</c></rc></set></array></atominfo>'''
        self.assertEqual(electron_charge_from_xml(header.encode()),-1)
        self.assertEqual(electron_charge_from_xml(header.replace('94','93').encode()),0)
        with self.assertRaises(ValueError):electron_charge_from_xml(b'<modeling>')
    def test_incomplete_calculation_is_not_a_label(self):
        header='<modeling><parameters><i name="NELM">2</i></parameters>'
        valid='''<calculation><scstep/>
<energy><i name="e_0_energy">-1</i><i name="e_fr_energy">-1</i></energy>
<structure><crystal><varray name="basis"><v>1 0 0</v><v>0 1 0</v><v>0 0 1</v></varray></crystal>
<varray name="positions"><v>0 0 0</v></varray></structure>
<varray name="forces"><v>0 0 0</v></varray>
<varray name="stress"><v>1 0 0</v><v>0 1 0</v><v>0 0 1</v></varray></calculation>'''
        frames,closed=completed_calculations((header+valid+'<calculation><scstep>').encode())
        self.assertEqual(len(frames),1)
        self.assertFalse(closed)
        self.assertEqual(frames[0]['energy_eV'],-1)
        frames,closed=completed_calculations((header+valid.replace('<scstep/>','<scstep/><scstep/>')+'</modeling>').encode())
        self.assertEqual(frames,[])
        self.assertTrue(closed)
