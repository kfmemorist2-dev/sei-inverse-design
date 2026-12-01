"""Actual Slurm GPU auxiliary energy reference with final-geometry cut/k checks."""
from pathlib import Path
import hashlib
import json
import math
import os
import re
import shutil
import sys
import numpy as np

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT/'scripts'))
import run_bulk_pilot as bulk
from queue_dedicated_DFT_parity import charge_and_result
from periodic_DFT_contract import compare_static,assess_relaxed


def write_static_incar(source,destination,changes):
    text=source.read_text()
    kept=[line for line in text.splitlines() if line.split('=',1)[0].strip().upper() not in changes]
    destination.write_text('\n'.join(kept)+'\n'+''.join(key+' = '+str(value)+'\n' for key,value in changes.items()))


def main():
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES') or not os.getenv('SEI_VASP_GPU_APPROVAL'):
        raise RuntimeError('Actual approved Slurm GPU allocation required')
    if os.environ.get('SLURM_ARRAY_TASK_ID')!='0':raise ValueError('Single explicit auxiliary reference only')
    campaign=ROOT/'campaigns/carbon_contact_reference_DFT_v1';folder=campaign/'C_diamond'
    for name,digest in json.loads((campaign/'input_hashes.json').read_text()).items():
        if hashlib.sha256((campaign/name).read_bytes()).hexdigest()!=digest:raise ValueError('Frozen auxiliary reference changed')
    if (folder/'status.json').exists():raise ValueError('Existing auxiliary attempt requires explicit closed-stage review, never duplicate it')
    os.environ.update(SEI_BULK_CAMPAIGN=str(campaign),SEI_STOP_AFTER_RELAX='1')
    bulk.main()
    state=json.loads((folder/'status.json').read_text())
    allowed=['relaxation_complete_pending_GPU_elastic_certification','relaxation_stress_failed']
    if state['stage'] not in allowed:return
    try:
        convergence=json.loads((folder/'convergence.json').read_text())
        if not convergence['accepted']:raise ValueError('Initial cut/k gate failed')
        selected=convergence['chosen'];cut=int(re.search(r'(\d+)$',selected)[1])
        mesh=[int(v) for v in (folder/selected/'KPOINTS').read_text().splitlines()[3].split()]
        strict=folder/'strict_relax';strict.mkdir()
        shutil.copy2(folder/'relax/INCAR',strict/'INCAR');shutil.copy2(folder/selected/'KPOINTS',strict/'KPOINTS')
        state['stage']='actual_GPU_strict_auxiliary_relaxation';bulk.save(folder/'status.json',state)
        bulk.run(strict,folder/'relax/CONTCAR',folder/'POTCAR')
        thresholds=dict(energy_eV_atom=.001,stress_GPa=.05,force_difference_eV_A=.01,
            relaxed_fmax_eV_A=.005,relaxed_stress_component_GPa=.05)
        rows=[]
        for name,encut,kmesh in [('final_reference',cut,mesh),('final_cutoff_check',cut+200,mesh),
                ('final_kpoint_check',cut,[math.ceil(v*1.3) for v in mesh])]:
            leaf=folder/name;leaf.mkdir()
            write_static_incar(strict/'INCAR',leaf/'INCAR',dict(ENCUT=encut,IBRION=-1,NSW=0,ISIF=2));(leaf/'KPOINTS').write_text('Final geometry convergence mesh\n0\nGamma\n'+' '.join(map(str,kmesh))+'\n0 0 0\n')
            state['stage']='actual_GPU_'+name;bulk.save(folder/'status.json',state)
            bulk.run(leaf,strict/'CONTCAR',folder/'POTCAR');raw=charge_and_result(leaf)
            if raw['charge_e']!=0 or raw['NELECT']!=8 or len(raw['forces_eV_A'])!=2:raise ValueError('Actual auxiliary charge/atom contract differs')
            rows.append(dict(name=name,energy_eV=raw['energy_eV'],forces_eV_A=raw['forces_eV_A'].tolist(),
                stress_VASP_compressive_GPa=(raw['stress_VASP_kbar']*.1).tolist(),ENCUT_eV=encut,kmesh=kmesh,
                XML_sha256=hashlib.sha256((leaf/'vasprun.xml').read_bytes()).hexdigest()))
            bulk.save(folder/'final_checks_partial.json',dict(results=rows))
        checks=[dict(candidate=r['name'],**compare_static(rows[0],r,thresholds)) for r in rows[1:]]
        geometry=assess_relaxed(rows[0],thresholds);accepted=geometry['accepted'] and all(r['accepted'] for r in checks)
        result=dict(phase='C_diamond',chemical_formula='C',role='auxiliary_Li_contact_product_reference',energy_reference_accepted=accepted,
            energy_per_formula_eV=rows[0]['energy_eV']/2 if accepted else None,formula_units_in_cell=2,
            final_geometry_checks=geometry,final_cut_k_checks=checks,results=rows,initial_convergence=convergence,
            source_CIF_sha256=json.loads((folder/'provenance.json').read_text())['source_provenance']['source_CIF_sha256'],
            PAW_metadata=json.loads((folder/'paw_metadata.json').read_text()),method='PBE_PAW54_scalar_relativistic_no_SOC',
            charge_e=0,NELECT=8,thermodynamic_scope='0K E0 of diamond carbon only. Not a complete Li-C-O hull, equilibrium carbon allotrope, or actual SEI carbon morphology.',
            reduction_reaction_energy_eV=None,full_phonon_stability_verified=False,ionic_conductivity_S_cm=None)
        bulk.save(folder/'result.json',result)
        state['stage']='auxiliary_energy_reference_complete' if accepted else 'final_geometry_or_convergence_requires_review'
        state['energy_reference_accepted']=accepted;bulk.save(folder/'status.json',state)
    except Exception as exc:
        state.update(stage='failed_requires_review',error=str(exc));bulk.save(folder/'status.json',state);raise


if __name__=='__main__':main()
