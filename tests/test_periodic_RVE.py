import unittest
import sys
from pathlib import Path
import numpy as np
from pymatgen.core import Structure,Lattice
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from build_periodic_multiphase_RVEs import audit


class PeriodicRVEPhysics(unittest.TestCase):
    def sample(self):
        species=[];positions=[];phase=[]
        for z in [0.,2.]:
            species+=['Li','F'];positions += [[0,0,z],[3,0,z]];phase+=['LiF']*2
        for z in [4.,6.]:
            species+=['S','Li','Li'];positions += [[0,0,z],[2,2,z],[4,4,z]];phase+=['Li2S']*3
        return Structure(Lattice.orthorhombic(6,6,8),species,positions,coords_are_cartesian=True,
            site_properties={'phase_label':phase})

    def test_dipole_is_invariant_under_periodic_translation(self):
        s=self.sample();a=audit(s,{'LiF':20,'Li2S':40})
        s.translate_sites(range(len(s)),[0,0,.375],frac_coords=True,to_unit_cell=True)
        b=audit(s,{'LiF':20,'Li2S':40})
        self.assertEqual(a['periodic_unlike_interfaces'],2)
        for phase in ['LiF','Li2S']:
            self.assertAlmostEqual(a['phases'][phase]['formal_normal_dipole_density_e_per_A'],
                b['phases'][phase]['formal_normal_dipole_density_e_per_A'])

    def test_roundoff_at_the_periodic_boundary_does_not_polarize_layer(self):
        s=self.sample();s.translate_sites([0],[0,0,-1e-14],frac_coords=False,to_unit_cell=True)
        result=audit(s,{'LiF':20,'Li2S':40})
        self.assertAlmostEqual(result['phases']['LiF']['formal_normal_dipole_density_e_per_A'],0,places=10)

    def test_vacuum_is_rejected(self):
        s=self.sample();lattice=Lattice.orthorhombic(6,6,25)
        expanded=Structure(lattice,[site.specie for site in s],s.cart_coords,coords_are_cartesian=True,
            site_properties=s.site_properties)
        with self.assertRaisesRegex(ValueError,'empty slab'):audit(expanded,{'LiF':20,'Li2S':40})


if __name__=='__main__':unittest.main()
