from pathlib import Path
import sys,unittest
import numpy as np
from ase import Atoms
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from periodic_path_geometry import continuous_atom_path

class PeriodicPathGeometry(unittest.TestCase):
    def test_wrapped_endpoint_does_not_create_a_long_backwards_hop(self):
        images=[Atoms('Li',positions=[[x,0,0]],cell=np.eye(3)*10,pbc=True) for x in [9.,9.5,0.,.5]]
        report=continuous_atom_path(images,0)
        np.testing.assert_allclose(report['continuous_net_displacement_A'],[1.5,0,0])
        self.assertEqual(report['raw_endpoint_minus_continuous_lattice_image'],[-1,0,0])
    def test_half_cell_step_requires_more_path_evidence(self):
        images=[Atoms('Li',positions=[[x,0,0]],cell=np.eye(3)*10,pbc=True) for x in [0.,5.]]
        with self.assertRaises(ValueError):continuous_atom_path(images,0)

if __name__=='__main__':unittest.main()
