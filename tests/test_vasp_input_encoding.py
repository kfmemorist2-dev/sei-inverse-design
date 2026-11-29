from pathlib import Path
import hashlib
import sys
import tempfile
import unittest
from pymatgen.io.vasp import Poscar

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from normalize_VASP_text_inputs import normalize_vasp_text_inputs


class VaspInputCompatibility(unittest.TestCase):
    def test_windows_inputs_preserve_atomic_geometry_and_paw_bytes(self):
        text='Li\n1.0\n3 0 0\n0 3 0\n0 0 3\nLi\n1\nDirect\n.1 .2 .3\n'
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            for name,value in [('POSCAR',text),('INCAR','ENCUT = 750\nNELECT = 2\n'),('KPOINTS','Gamma\n0\nGamma\n1 1 1\n0 0 0\n')]:
                (root/name).write_bytes(value.replace('\n','\r\n').encode())
            paw=b'PRIVATE_TEST_SENTINEL\r\n';(root/'POTCAR').write_bytes(paw)
            original=(root/'POSCAR').read_bytes();report=normalize_vasp_text_inputs(root)
            self.assertEqual((root/'POTCAR').read_bytes(),paw)
            self.assertEqual(report['files']['POSCAR']['source_sha256'],hashlib.sha256(original).hexdigest())
            self.assertEqual((root/'POSCAR').read_bytes(),text.encode())
            structure=Poscar.from_str(text).structure
            parsed=Poscar.from_file(root/'POSCAR').structure
            self.assertEqual(structure,parsed)
            self.assertTrue(all(r['CRLF_converted'] for r in report['files'].values()))


if __name__=='__main__':unittest.main()
