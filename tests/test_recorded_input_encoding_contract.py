from pathlib import Path
import sys,unittest,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from recorded_input_encoding_contract import require_recorded_LF_input

class RecordedEncodingContract(unittest.TestCase):
    def setUp(self):
        self.source=b'ENCUT = 950\r\nNELECT = 110\r\n';self.executed=self.source.replace(b'\r\n',b'\n')
        self.sha=lambda b:hashlib.sha256(b).hexdigest()
        self.record=dict(conversion='CRLF_to_LF_only',POTCAR_touched=False,numeric_text_and_geometry_unchanged=True,
            files={'INCAR':dict(source_sha256=self.sha(self.source),executed_sha256=self.sha(self.executed),CRLF_converted=True)})
    def test_recorded_exact_line_ending_conversion_passes(self):
        self.assertTrue(require_recorded_LF_input('INCAR',self.source,self.executed,self.sha(self.source),self.record)['CRLF_converted'])
    def test_numeric_change_rejected_even_with_forged_matching_execution_hash(self):
        changed=self.executed.replace(b'950',b'650');self.record['files']['INCAR']['executed_sha256']=self.sha(changed)
        with self.assertRaises(ValueError):require_recorded_LF_input('INCAR',self.source,changed,self.sha(self.source),self.record)
    def test_missing_conversion_witness_rejected(self):
        with self.assertRaises(ValueError):require_recorded_LF_input('INCAR',self.source,self.executed,self.sha(self.source),{})
    def test_changed_frozen_source_rejected(self):
        with self.assertRaises(ValueError):require_recorded_LF_input('INCAR',self.source+b' ',self.executed,self.sha(self.source),self.record)

if __name__=='__main__':unittest.main()
