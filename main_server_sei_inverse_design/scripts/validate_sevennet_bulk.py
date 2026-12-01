"""Validate pinned SevenNet against neutral DFT bulk derivatives before MD.

Passing this screen does not admit interfaces, charged defects or fracture MD.
"""
from pathlib import Path
import hashlib
import importlib.metadata
import json
import os
import numpy as np

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    import torch
    import sevenn
    from sevenn.calculator import SevenNetCalculator
    from ase.io import read
    torch.set_num_threads(int(os.environ.get('SLURM_CPUS_PER_TASK','2')))
    checkpoint=Path(sevenn.__file__).parent/'pretrained_potentials/SevenNet_0__11Jul2024/checkpoint_sevennet_0.pth'
    if not checkpoint.exists():raise FileNotFoundError('Pinned checkpoint absent; do not silently substitute another model')
    calc=SevenNetCalculator(model=str(checkpoint),device='cpu')
    records=[]
    for phase in ['LiF','Li2S','AgF','Ag2S']:
        d=ROOT/'campaigns/bulk_pilot_v1'/phase
        if not (d/'relax/completed.json').exists():continue
        chosen=json.loads((d/'convergence.json').read_text())
        if not chosen['accepted']:continue
        frames=[('relax_final',read(d/'relax/vasprun.xml',index=-1,format='vasp-xml'))]
        if (d/'elastic/completed.json').exists():
            frames.extend((f'elastic_{i:03d}',a) for i,a in enumerate(read(d/'elastic/vasprun.xml',index=':',format='vasp-xml')))
        # Same-geometry phase reference cancels constant elemental energy zeros;
        # this is a derivative test, not a cross-phase formation-energy test.
        e_dft0=e_model0=None
        for name,reference in frames:
            e_dft=float(reference.get_potential_energy())
            f_dft=reference.get_forces(apply_constraint=False)
            s_dft=reference.get_stress(voigt=False)
            sample=reference.copy();sample.calc=calc
            e_model=float(sample.get_potential_energy())
            f_model=sample.get_forces(apply_constraint=False)
            s_model=sample.get_stress(voigt=False)
            if e_dft0 is None:e_dft0,e_model0=e_dft,e_model
            records.append(dict(phase=phase,frame=name,atoms=len(sample),
                DFT_delta_E_eV_atom=float((e_dft-e_dft0)/len(sample)),
                relative_energy_error_eV_atom=float(((e_model-e_model0)-(e_dft-e_dft0))/len(sample)),
                force_component_MAE_eV_A=float(abs(f_model-f_dft).mean()),
                force_component_max_error_eV_A=float(abs(f_model-f_dft).max()),
                stress_component_MAE_GPa=float(abs(s_model-s_dft).mean()*160.21766208),
                source='neutral_completed_DFT_bulk_only'))
    summaries=[]
    for phase in sorted({r['phase'] for r in records}):
        rr=[r for r in records if r['phase']==phase]
        metrics=dict(max_relative_energy_error_eV_atom=max(abs(r['relative_energy_error_eV_atom']) for r in rr),
            mean_force_component_MAE_eV_A=float(np.mean([r['force_component_MAE_eV_A'] for r in rr])),
            max_stress_component_MAE_GPa=max(r['stress_component_MAE_GPa'] for r in rr))
        coverage=len(rr)>=7 and max(abs(r['DFT_delta_E_eV_atom']) for r in rr)>1e-5
        accepted=(coverage and metrics['max_relative_energy_error_eV_atom']<=.01 and
            metrics['mean_force_component_MAE_eV_A']<=.1 and metrics['max_stress_component_MAE_GPa']<=.5)
        summaries.append(dict(phase=phase,frames=len(rr),metrics=metrics,
            derivative_coverage_sufficient=bool(coverage),
            passed_neutral_bulk_derivative_screen=accepted))
    report=dict(checkpoint=str(checkpoint),sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
        sevenn_version=importlib.metadata.version('sevenn'),torch_version=torch.__version__,
        dtype='checkpoint_default',records=records,summaries=summaries,
        criteria=dict(relative_energy_eV_atom=.01,mean_force_MAE_eV_A=.1,max_stress_MAE_GPa=.5),
        criteria_scope='proposed_pilot_screen_not_universal_accuracy_limits',
        interface_MD_admitted=False,charged_defects_admitted=False,fracture_MD_admitted=False,
        missing_validation=['interfaces','defects','finite_temperature','fracture_and_large_strain','cross_phase_reactions'],
        training_data_overlap='Pretrained on MPTrj; no claim of chemical-system holdout in foundation training')
    (ROOT/'reports/SevenNet_neutral_bulk_validation.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(summaries,indent=2))

if __name__=='__main__':main()
