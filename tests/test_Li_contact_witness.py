from pathlib import Path
import copy
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from Li_contact_witness_contract import reaction_witness,METHOD


def entry(formula,energy,paw,strict=True):
    return dict(chemical_formula=formula,energy_reference_accepted=True,method=METHOD,
        energy_eV_formula=energy,paw_sha256=paw,strict_geometry_gate_passed=strict,numerical_target_eV_atom=.001)


class ReactionWitnessPhysics(unittest.TestCase):
    def setUp(self):
        self.reaction=dict(id='carbonate_diamond',reactants={'Li2CO3':1,'Li':4},products={'Li2O':3,'C':1},
            phase_references={'C':'C_diamond'},must_use_strict_geometry=True)
        self.energies={'Li2CO3':entry('Li2CO3',-10,{'Li_sv':'li','O':'o','C':'c'}),
            'Li':entry('Li',-1,{'Li_sv':'li'}),'Li2O':entry('Li2O',-4,{'Li_sv':'li','O':'o'}),
            'C_diamond':entry('C',-3,{'C':'c'})}

    def test_diamond_reference_cannot_silently_fall_back_to_graphite(self):
        del self.energies['C_diamond'];self.energies['C_graphite']=entry('C',-3.1,{'C':'c'})
        result=reaction_witness(self.reaction,self.energies)
        self.assertIsNone(result['delta_E_eV_reaction']);self.assertIn('C_diamond',result['missing'])

    def test_uphill_single_route_does_not_prove_global_stability(self):
        self.energies['C_diamond']['energy_eV_formula']=-1
        result=reaction_witness(self.reaction,self.energies)
        self.assertGreater(result['delta_E_eV_reaction'],0)
        self.assertFalse(result['global_thermodynamic_stability_proven'])

    def test_wrong_functional_or_shared_PAW_refused(self):
        bad=copy.deepcopy(self.energies);bad['Li2O']['paw_sha256']['O']='different'
        with self.assertRaisesRegex(ValueError,'PAW hash'):reaction_witness(self.reaction,bad)
        bad=copy.deepcopy(self.energies);bad['Li']['method']='HSE06'
        with self.assertRaisesRegex(ValueError,'PBE'):reaction_witness(self.reaction,bad)

    def test_strict_geometry_pending_prevents_new_reaction_admission(self):
        self.energies['Li2CO3']['strict_geometry_gate_passed']=False
        result=reaction_witness(self.reaction,self.energies)
        self.assertIsNone(result['delta_E_eV_reaction']);self.assertIn('Li2CO3',result['missing'])

    def test_nonfinite_energy_cannot_be_reported_as_an_uphill_route(self):
        self.energies['C_diamond']['energy_eV_formula']=float('nan')
        with self.assertRaisesRegex(ValueError,'Finite energy'):reaction_witness(self.reaction,self.energies)


if __name__=='__main__':unittest.main()
