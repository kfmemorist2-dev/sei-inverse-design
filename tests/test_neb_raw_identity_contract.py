import sys
import unittest
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from neb_raw_identity_contract import paw_signature, require_same_paw, require_normal_gpu_termination


def xml(title='PAW_PBE Li_sv 23Jan2001', element='Li', count=3, valence=3):
    return f'''<modeling><atominfo><array name="atomtypes">
    <field>atomspertype</field><field>element</field><field>valence</field><field>pseudopotential</field>
    <set><rc><c>{count}</c><c>{element}</c><c>{valence}</c><c>{title}</c></rc></set>
    </array></atominfo></modeling>'''.encode()


class TestRawIdentity(unittest.TestCase):
    def test_same_electron_count_does_not_hide_changed_paw(self):
        expected=paw_signature(xml())
        self.assertEqual(require_same_paw(xml(),expected),expected)
        with self.assertRaisesRegex(ValueError,'differs'):
            require_same_paw(xml(title='PAW_PBE Li_sv 06Sep2000'),expected)

    def test_composition_and_slot_identity_are_checked(self):
        expected=paw_signature(xml())
        with self.assertRaises(ValueError):require_same_paw(xml(count=4),expected)
        with self.assertRaisesRegex(ValueError,'slot'):paw_signature(xml(element='N'))
        with self.assertRaises(ValueError):paw_signature(b'<modeling/>')

    def test_gpu_banner_alone_does_not_prove_normal_completion(self):
        banner=b'OpenACC runtime initialized'
        with self.assertRaisesRegex(ValueError,'termination'):
            require_normal_gpu_termination(b'partial output',banner)
        require_normal_gpu_termination(b'General timing and accounting',banner)
        with self.assertRaisesRegex(ValueError,'GPU'):
            require_normal_gpu_termination(b'General timing and accounting',b'')
