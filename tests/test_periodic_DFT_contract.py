import sys
from pathlib import Path
import numpy as np
import unittest
import copy

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from periodic_DFT_contract import compare_static,assess_relaxed,verify_static_control_settings


class PeriodicDFTDerivativeGates(unittest.TestCase):
    def controls(self):
        base=dict(INCAR=dict(ENCUT=950,IBRION=-1,NSW=0,GGA='PE',ISPIN=1),kmesh=[8,8,4],gamma_centered=True,offset=[0,0,0])
        cut=copy.deepcopy(base);cut['INCAR']['ENCUT']=1150
        fine=copy.deepcopy(base);fine['kmesh']=[11,11,6]
        return base,cut,fine

    def test_actual_stronger_settings_not_identical_outputs_required(self):
        a,b,c=self.controls();self.assertTrue(verify_static_control_settings(a,b,c)['actual_settings_verified'])
        with self.assertRaises(ValueError):verify_static_control_settings(a,a,c)

    def test_k_refinement_cannot_change_functional_or_shift(self):
        a,b,c=self.controls();c['INCAR']['LHFCALC']=True
        with self.assertRaises(ValueError):verify_static_control_settings(a,b,c)
        a,b,c=self.controls();c['offset']=[.5,.5,.5]
        with self.assertRaises(ValueError):verify_static_control_settings(a,b,c)

    def test_nonfinite_cutoff_or_unresolved_mesh_not_a_control(self):
        a,b,c=self.controls();b['INCAR']['ENCUT']=float('nan')
        with self.assertRaises(ValueError):verify_static_control_settings(a,b,c)
        a,b,c=self.controls();c['kmesh']=[8,8,4]
        with self.assertRaises(ValueError):verify_static_control_settings(a,b,c)

    def test_zero_hydrostatic_pressure_does_not_hide_shear(self):
        row=dict(forces_eV_A=np.zeros((2,3)),stress_VASP_compressive_GPa=[[0,.3,0],[.3,0,0],[0,0,0]])
        self.assertFalse(assess_relaxed(row,dict(relaxed_fmax_eV_A=.005,relaxed_stress_component_GPa=.05))['accepted'])


    def test_one_unconverged_atom_cannot_be_hidden_by_average_force(self):
        force=np.zeros((100,3)); force[99,0]=.02
        row=dict(forces_eV_A=force,stress_VASP_compressive_GPa=np.zeros((3,3)))
        self.assertFalse(assess_relaxed(row,dict(relaxed_fmax_eV_A=.005,relaxed_stress_component_GPa=.05))['accepted'])


    def test_energy_convergence_alone_does_not_certify_elastic_derivatives(self):
        a=dict(energy_eV=0,forces_eV_A=np.zeros((2,3)),stress_VASP_compressive_GPa=np.zeros((3,3)))
        b=dict(a,stress_VASP_compressive_GPa=np.diag([0,0,.1]))
        check=compare_static(a,b,dict(energy_eV_atom=.001,stress_GPa=.05,force_difference_eV_A=.01))
        self.assertFalse(check['accepted']); self.assertEqual(check['energy_eV_atom'],0)


if __name__=='__main__': unittest.main()
