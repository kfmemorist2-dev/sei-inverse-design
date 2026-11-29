"""End-to-end geometry smoke test using explicitly synthetic crystal inputs."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from pymatgen.core import Lattice, Structure

ROOT = Path(__file__).resolve().parents[1]

class InterfaceSmokeTest(unittest.TestCase):
    def test_synthetic_geometry(self):
        # An ideal rocksalt toy with a chosen lattice, not an experimental CIF.
        with tempfile.TemporaryDirectory() as folder:
            d=Path(folder)
            s=Structure.from_spacegroup('Fm-3m', Lattice.cubic(4.0),
                                       ['Li','F'],[[0,0,0],[0.5,0.5,0.5]])
            s.to(filename=str(d/'toy.cif'))
            proc=subprocess.run([sys.executable,str(ROOT/'scripts/build_interface.py'),
                '--substrate',str(d/'toy.cif'),'--film',str(d/'toy.cif'),
                '--substrate-hkl','1','0','0','--film-hkl','1','0','0',
                '--max-candidates','1','--max-area','30','--output',str(d/'out')],
                capture_output=True,text=True,timeout=90)
            self.assertEqual(proc.returncode,0,proc.stderr)
            m=json.loads((d/'out/manifest.json').read_text())
            self.assertEqual(len(m['candidates']),1)
            built=Structure.from_file(d/'out/candidate-0001.cif')
            self.assertGreater(len(built),len(s))
            self.assertGreater(m['candidates'][0]['minimum_periodic_distance_A'],0.5)
