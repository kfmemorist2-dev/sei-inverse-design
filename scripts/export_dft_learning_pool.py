"""Traceable neutral DFT pool; chemical groups stay together, no random split."""
from pathlib import Path
import hashlib
import json
import os
import sys
import numpy as np

ROOT=Path('<HPC_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT/'scripts'))
from run_bulk_pilot import parse_static

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    from ase.io import read,write
    from ase.calculators.singlepoint import SinglePointCalculator
    entries=json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())
    dest=ROOT/'datasets/neutral_bulk_v1';dest.mkdir(parents=True,exist_ok=True)
    old_manifest=dest/'manifest.json'
    previous_consumers=json.loads(old_manifest.read_text()).get('consumed_by_model_candidates',[]) if old_manifest.exists() else []
    manifest=[];issues=[]
    for entry in entries:
        phase=entry['phase'];d=ROOT/'campaigns/bulk_pilot_v1'/phase
        phase_frames=[]
        for stage in ['relax','elastic','elastic_halfstep']:
            sd=d/stage;xml=sd/'vasprun.xml'
            if not (sd/'completed.json').exists():continue
            try:
                parse_static(sd)
                conv=json.loads((d/'convergence.json').read_text())
                if not conv['accepted']:raise ValueError('convergence gate not passed')
                digest=hashlib.sha256(xml.read_bytes()).hexdigest()
                frames=read(xml,index=':',format='vasp-xml')
                for i,reference in enumerate(frames):
                    e0=float(reference.get_potential_energy())
                    free=float(reference.get_potential_energy(force_consistent=True))
                    difference=abs(e0-free)/len(reference)
                    if difference>.0001:
                        issues.append(dict(phase=phase,stage=stage,frame=i,
                            reason='E0_free_energy_difference_above_0.1meV_atom',difference_eV_atom=difference));continue
                    forces=reference.get_forces(apply_constraint=False)
                    stress=reference.get_stress()
                    if not all(np.isfinite(a).all() for a in [forces,stress,np.array([e0,free])]):raise ValueError('nonfinite label')
                    atoms=reference.copy();atoms.set_constraint()
                    atoms.info=dict(phase=phase,source_stage=stage,source_frame=i,
                        structure_family=phase+'_COD_'+entry['cod_id'],
                        split_group='Ag_chemical_holdout' if 'Ag' in phase else 'development_pool_unsplit',
                        source_xml_sha256=digest,source_DFT_E0_eV=e0,source_DFT_free_energy_eV=free,
                        E0_free_difference_eV_atom=difference,energy_label='DFT_E0_smearing_bounded',
                        charge_e=0,DFT_protocol=entry['method'],cutoff_stage=conv['chosen'])
                    atoms.calc=SinglePointCalculator(atoms,energy=e0,forces=forces,stress=stress)
                    phase_frames.append(atoms)
                manifest.append(dict(phase=phase,stage=stage,source_xml_sha256=digest,
                    source_frames=len(frames),structure_family=phase+'_COD_'+entry['cod_id']))
            except Exception as exc:issues.append(dict(phase=phase,stage=stage,error=str(exc)))
        if phase_frames:write(dest/(phase+'.extxyz'),phase_frames,format='extxyz')
    counts={p.stem:len(read(p,index=':',format='extxyz')) for p in dest.glob('*.extxyz')}
    report=dict(frame_counts=counts,sources=manifest,issues=issues,
        energy_units='eV_total',force_units='eV/Angstrom',stress_units='eV/Angstrom^3_ASE_tensile_positive',
        energy_definition='VASP e_0_energy with |E0-F|/N <= 0.1 meV/atom; F retained separately',
        charged_defects_included=False,random_train_validation_split_allowed=False,
        training_status='current_pool_version_not_necessarily_consumed_by_prior_candidates',
        consumed_by_model_candidates=previous_consumers,
        heldout_policy='All Ag phases reserved; same COD parent and its strains/displacements stay in one group',
        missing_domains=['interfaces','large_strain','finite_temperature','defects','reaction_products'])
    (dest/'manifest.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
