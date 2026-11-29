import unittest
import sys
from pathlib import Path
import numpy as np
from pymatgen.core import Structure
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from polar_layer_compensation import component_layers,selected_patterns,compensated_coordinates,OXI

def fixture():
    symbols=[];positions=[];labels=[]
    xy=[(0,0),(4,0),(0,4),(4,4)]
    for z in [2,4]:
        for x,y in xy:symbols.append('Li');positions.append([x,y,z]);labels.append('substrate')
        for x,y in [(2,2),(6,6)]:symbols.append('S');positions.append([x,y,z+1]);labels.append('substrate')
    for z in [7,9]:
        for x,y in xy:symbols.append('Ag');positions.append([x,y,z]);labels.append('film')
        for x,y in xy:symbols.append('Ag');positions.append([x,y,z+1]);labels.append('film')
        for x,y in [(2,2),(6,2),(2,6),(6,6)]:symbols.append('S');positions.append([x,y,z+1]);labels.append('film')
    return Structure(np.diag([8,8,30]),symbols,positions,coords_are_cartesian=True,site_properties={'interface_label':labels})

class CompensationTests(unittest.TestCase):
    def test_four_atom_conserving_schemes_cancel_each_component_dipole(self):
        s=fixture();components={label:component_layers(s,label) for label in ['substrate','film']}
        for a in ['cation','anion']:
            for b in ['cation','anion']:
                kinds=dict(substrate=a,film=b);patterns={label:selected_patterns(s,c,kinds[label],limit=1)[0] for label,c in components.items()}
                cart,cell,moves=compensated_coordinates(s,components,kinds,patterns)
                self.assertTrue(moves);self.assertAlmostEqual(cell[2,2],32)
                for label,c in components.items():
                    self.assertAlmostEqual(sum(OXI[s[i].specie.symbol]*cart[i,2] for i in c['indices']),0,places=10)
                top=max(cart[components['substrate']['indices'],2]);bottom=min(cart[components['film']['indices'],2])
                self.assertAlmostEqual(bottom-top,2)
    def test_fractional_ion_compensation_rejected(self):
        s=Structure(np.diag([5,5,15]),['Ag','Ag','S'],[[0,0,2],[2,2,2],[1,1,3]],coords_are_cartesian=True,site_properties={'interface_label':['film']*3})
        c=component_layers(s,'film')
        with self.assertRaisesRegex(ValueError,'No integer'):selected_patterns(s,c,'anion')
    def test_nonuniform_charge_stack_cannot_use_simple_derivation(self):
        s=fixture();s.translate_sites([0],[0,0,.1],frac_coords=False)
        with self.assertRaises(ValueError):component_layers(s,'substrate')

if __name__=='__main__':unittest.main()
