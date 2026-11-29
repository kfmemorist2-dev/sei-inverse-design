from pathlib import Path
import hashlib
import json
import sys
import tempfile
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from native_elastic_contract import require_native_certificate,assess_tensor,read_native_tensor,native_workflow_from_incar_text


class NativeGPUCertificate(unittest.TestCase):
    def test_flag_is_not_certificate(self):
        for value in [None,'1','true']:
            with self.assertRaises(ValueError):require_native_certificate(value,'binary',hostname='host')

    def test_tensor_units_norm_and_instability(self):
        c=np.eye(6)*50
        self.assertTrue(assess_tensor(c,c+.001*np.eye(6),.005,.1)['accepted'])
        self.assertFalse(assess_tensor(c,c+np.eye(6),.005,.1)['accepted'])
        c[0,0]=-1
        self.assertFalse(assess_tensor(c,c,.005,.1)['accepted'])

    def test_actual_functional_and_finite_difference_scope(self):
        text='GGA = PE\nIBRION = 6\nISIF = 3\nNFREE = 4\nISPIN = 1\n'
        self.assertEqual(native_workflow_from_incar_text(text)['NFREE'],4)
        with self.assertRaises(ValueError):native_workflow_from_incar_text(text+'LHFCALC = .TRUE.\n')
        with self.assertRaises(ValueError):native_workflow_from_incar_text(text.replace('GGA = PE','GGA = PS'))

    def test_certificate_binds_host_binary_and_actual_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);xml=root/'vasprun.xml';xml.write_bytes(b'<modeling/>')
            labels=['XX','YY','ZZ','XY','YZ','ZX'];c=np.eye(6)*500
            outcar=root/'OUTCAR';outcar.write_text('TOTAL ELASTIC MODULI (kBar)\n'+'\n'.join(
                label+' '+' '.join(str(v) for v in c[i]) for i,label in enumerate(labels)))
            sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
            report=root/'result.json';report.write_text(json.dumps(dict(native_elastic_workflow_accepted=True,
                results=[dict(native_tensor_comparison=dict(accepted=True),native_quantum_output_dir=str(root),
                    XML_sha256=sha(xml),native_OUTCAR_sha256=sha(outcar),Cij_GPa=read_native_tensor(outcar).tolist())])))
            certificate=root/'certificate.json';data=dict(accepted=True,hostname='host',binary_sha256='binary',
                workflow=dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE'),calibration_report_file=str(report),calibration_report_sha256=sha(report))
            certificate.write_text(json.dumps(data))
            require_native_certificate(certificate,'binary',hostname='host')
            with self.assertRaises(ValueError):require_native_certificate(certificate,'different',hostname='host')
            with self.assertRaises(ValueError):require_native_certificate(certificate,'binary',hostname='another_host')
            outcar.write_text(outcar.read_text().replace('500.0','501.0'))
            with self.assertRaises(ValueError):require_native_certificate(certificate,'binary',hostname='host')


if __name__=='__main__':unittest.main()
