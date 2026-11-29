from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from analyze_elastic import read_tensor
from run_bulk_pilot import parse_static,allocation_rank_count

class VaspParserTests(unittest.TestCase):
    def test_live_allocation_overrides_saved_task_count(self):
        report='JobId=123 NumCPUs=2 NumTasks=2 CPUs/Task=1 '
        self.assertEqual(allocation_rank_count(report),2)
        self.assertEqual(allocation_rank_count('NumCPUs=8 NumTasks=4 CPUs/Task=2'),4)
    def test_tensor_shear_order_and_units(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'OUTCAR'
            labels=['XX','YY','ZZ','XY','YZ','ZX']
            p.write_text('TOTAL ELASTIC MODULI (kBar)\n Direction XX YY ZZ XY YZ ZX\n-----\n'+
                '\n'.join(label+' '+' '.join(str((i+1)*100 if j==i else 0) for j in range(6))
                          for i,label in enumerate(labels))+'\n-----\n')
            self.assertEqual(np.diag(read_tensor(p)).tolist(),[10,20,30,50,60,40])
    def test_failed_earlier_scf_cannot_be_hidden_by_last_step(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'vasprun.xml'
            p.write_text('<modeling><parameters><i name="NELM">2</i></parameters>'+
                '<calculation><scstep/><scstep/></calculation>'+
                '<calculation><scstep/></calculation></modeling>')
            with self.assertRaisesRegex(ValueError,'at least one'):
                parse_static(Path(d))
    def test_volume_fraction_grid(self):
        from enumerate_mixtures import simplex
        self.assertEqual(len(list(simplex(3,10))),36)
        self.assertTrue(all(sum(row)==10 and min(row)>0 for row in simplex(3,10)))
    def test_reaction_conservation(self):
        from analyze_Li_contact import balance
        balance(dict(id='ok',reactants={'Ag2S':1,'Li':2},products={'Ag':2,'Li2S':1}))
        with self.assertRaisesRegex(ValueError,'Unbalanced'):
            balance(dict(id='bad',reactants={'Ag2S':1,'Li':1},products={'Ag':2,'Li2S':1}))
