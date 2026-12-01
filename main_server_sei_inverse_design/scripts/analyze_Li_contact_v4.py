"""Slurm-only raw-XML energy records and restricted reduction witnesses."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib
import json
import os
import re
import numpy as np
from queue_dedicated_DFT_parity import charge_and_result
from analyze_Li_contact import formula_counts
from Li_contact_witness_contract import reaction_witness,METHOD
from periodic_DFT_contract import compare_static

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def require_actual_method(leaf):
    text=(leaf/'INCAR').read_text()
    def tag(name,default):
        matches=re.findall(r'^\s*'+name+r'\s*=\s*([^!#;\n]+)',text,re.M|re.I)
        return matches[-1].strip().upper() if matches else default
    if tag('GGA','')!='PE' or tag('ISPIN','1')!='1':raise ValueError('Actual scalar PBE input differs')
    if any(tag(key,'F') not in ['F','FALSE','.FALSE.'] for key in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']):
        raise ValueError('Actual functional/spin/SOC differs from the raw PBE pool')


def load_stage(phase,formula,entry,folder,leaf):
    if not (leaf/'completed.json').exists():raise ValueError('No closed scientific calculation')
    require_actual_method(leaf)
    raw=charge_and_result(leaf);reported=json.loads((leaf/'completed.json').read_text())
    if raw['charge_e']!=0 or len(raw['forces_eV_A'])!=entry['input_atoms']:raise ValueError('Actual neutral composition differs')
    force=float(np.linalg.norm(raw['forces_eV_A'],axis=1).max());stress=float(np.max(np.abs(raw['stress_VASP_kbar']))*.1)
    if not np.isfinite([raw['energy_eV'],force,stress]).all():raise ValueError('Nonfinite quantum energy or derivatives')
    if abs(raw['energy_eV']-reported['energy_eV'])>1e-7 or abs(force-reported['max_force_eV_A'])>1e-7:raise ValueError('Reported energy/force differs from raw XML')
    atoms=sum(formula_counts(formula).values());units=entry['input_atoms']/atoms
    if abs(units-round(units))>1e-8:raise ValueError('Noninteger formula normalization')
    if entry['method']!=METHOD:raise ValueError('Wrong PAW/XC method record')
    paw=json.loads((folder/'paw_metadata.json').read_text())
    return dict(phase_id=phase,chemical_formula=formula,method=METHOD,energy_eV_formula=raw['energy_eV']/units,
        formula_units_per_cell=int(round(units)),paw_sha256={r['species']:r['sha256'] for r in paw},
        energy_reference_accepted=force<=.012 and stress<=.1,strict_geometry_gate_passed=force<=.005 and stress<=.05,
        numerical_target_eV_atom=.001,actual_force_eV_A=force,actual_stress_component_GPa=stress,
        actual_NELECT=raw['NELECT'],actual_charge_e=raw['charge_e'],source_directory=str(leaf),
        source_XML_sha256=sha(leaf/'vasprun.xml'),source_completed_sha256=sha(leaf/'completed.json'),
        raw_zero_temperature_energy_semantics='VASP e_0_energy per explicit neutral formula; no MP energy corrections')


def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm metadata/postprocessing allocation required')
    executed_sources={name:dict(sha256=sha(ROOT/'scripts'/name),text=(ROOT/'scripts'/name).read_text()) for name in
        ['analyze_Li_contact_v4.py','Li_contact_witness_contract.py','queue_dedicated_DFT_parity.py','analyze_Li_contact.py']}
    config=json.loads((ROOT/'config/Li_contact_reactions_v2.json').read_text())
    energies={};issues={};entries=json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())
    for entry in entries:
        phase=entry['phase'];folder=ROOT/'campaigns/bulk_pilot_v1'/phase
        try:
            conv=json.loads((folder/'convergence.json').read_text())
            if not conv['accepted']:raise ValueError('Original numerical cut/k gate not passed')
            row=load_stage(phase,phase,entry,folder,folder/'relax')
            # A closed strict relax is enough for chemical energy; do not wait
            # for unrelated elastic displacements to finish. Its actual XML
            # and neutral composition still have to pass all energy gates.
            for candidate in sorted((ROOT/'campaigns/bulk_seed_relax_continuation_v1'/phase).glob('job_*'),
                                    key=lambda p:int(p.name.split('_')[-1])):
                parent=json.loads((candidate/'status.json').read_text())
                final_stage=parent.get('final_relaxation_stage','relax2')
                if final_stage not in ['relax1','relax2']:raise ValueError('Unknown strict relaxation-stage convention')
                leaf=candidate/final_stage
                if not (leaf/'completed.json').exists():continue
                if parent['source_CONTCAR_sha256']!=sha(folder/'relax/CONTCAR'):raise ValueError('Strict original parent identity differs')
                if parent.get('continuation_source'):
                    continued=Path(parent['continuation_source']).resolve()
                    if ROOT.resolve() not in continued.parents or sha(continued)!=parent['continuation_source_CONTCAR_sha256']:raise ValueError('Closed continuation source identity differs')
                    if parent.get('new_relaxation_stage_count')!=1 or (leaf/'POSCAR').read_bytes()!=continued.read_bytes():raise ValueError('Continued relaxation did not use the preserved geometry')
                strict=load_stage(phase,phase,entry,folder,leaf)
                strict['final_relaxation_stage']=final_stage
                if strict['strict_geometry_gate_passed']:
                    strict['original_geometry_record']=row;row=strict
            energies[phase]=row
        except (OSError,ValueError,KeyError) as exc:issues[phase]=str(exc)
    auxiliary=[('Li3P','Li3P','contact_reference_DFT_v1'),('C_diamond','C','carbon_contact_reference_DFT_v1')]
    for phase,formula,campaign in auxiliary:
        try:
            parent=ROOT/'campaigns'/campaign;folder=parent/phase
            entry=json.loads((parent/'manifest.json').read_text())[0]
            result_root=folder;result_path=folder/'result.json'
            result=json.loads(result_path.read_text());continued_reference=False
            for candidate in sorted((ROOT/'campaigns/auxiliary_energy_continuation_v1'/phase).glob('job_*'),key=lambda p:int(p.name.split('_')[-1])):
                if not (candidate/'result.json').exists():continue
                proposed=json.loads((candidate/'result.json').read_text())
                if proposed.get('energy_reference_accepted'):
                    if proposed['original_rejected_report_sha256']!=sha(folder/'result.json') or proposed['PAW_metadata']!=json.loads((folder/'paw_metadata.json').read_text()):raise ValueError('Accepted continuation changed original method/PAW lineage')
                    result_root=candidate;result_path=candidate/'result.json';result=proposed;continued_reference=True
            labels=['reference','cutoff','kfine'] if continued_reference else ['final_reference','final_cutoff_check','final_kpoint_check']
            relaxed=result_root/f"iteration_{result['iteration']:03d}/relax/CONTCAR" if continued_reference else folder/'strict_relax/CONTCAR'
            if not result['energy_reference_accepted']:raise ValueError('Auxiliary final-geometry/cut/k gates not passed')
            if not result['final_geometry_checks']['accepted'] or not all(r['accepted'] for r in result['final_cut_k_checks']):
                raise ValueError('Auxiliary final numerical checks incomplete')
            raw_checks=[];actual=[]
            for source in result['results']:
                leaf=result_root/source['relative_directory'] if continued_reference else folder/source['name'];require_actual_method(leaf);raw=charge_and_result(leaf)
                if sha(leaf/'vasprun.xml')!=source['XML_sha256'] or raw['charge_e']!=0 or raw['NELECT']!=result['NELECT'] or len(raw['forces_eV_A'])!=entry['input_atoms']:raise ValueError('Auxiliary actual charge/output differs')
                if (leaf/'POSCAR').read_bytes()!=relaxed.read_bytes():raise ValueError('Auxiliary final geometry changed across numerical checks')
                if abs(raw['energy_eV']-source['energy_eV'])>1e-7 or not np.allclose(raw['forces_eV_A'],source['forces_eV_A'],atol=1e-7,rtol=0) or not np.allclose(raw['stress_VASP_kbar']*.1,source['stress_VASP_compressive_GPa'],atol=1e-7,rtol=0):raise ValueError('Auxiliary reported derivatives differ')
                actual.append(dict(name=source['name'],energy_eV=raw['energy_eV'],forces_eV_A=raw['forces_eV_A'],stress_VASP_compressive_GPa=raw['stress_VASP_kbar']*.1))
            if [r['name'] for r in actual]!=labels:raise ValueError('Incomplete auxiliary numerical checks')
            raw_checks=[dict(name=r['name'],**compare_static(actual[0],r,dict(energy_eV_atom=.001,stress_GPa=.05,force_difference_eV_A=.01))) for r in actual[1:]]
            if not all(r['accepted'] for r in raw_checks):raise ValueError('Actual auxiliary cut/k sensitivity failed')
            ref=next(r for r in result['results'] if r['name']==labels[0])
            reference_leaf=result_root/ref['relative_directory'] if continued_reference else folder/'final_reference'
            row=load_stage(phase,formula,entry,folder,reference_leaf)
            row['independently_recomputed_final_cut_k_checks']=raw_checks
            source=next(r for r in result['results'] if r['name']==labels[0])
            if row['source_XML_sha256']!=source['XML_sha256'] or abs(row['energy_eV_formula']-result['energy_per_formula_eV'])>1e-7:
                raise ValueError('Auxiliary raw reference differs from its acceptance report')
            row.update(source_acceptance_report_sha256=sha(result_path),continued_auxiliary_reference=continued_reference,numerical_convergence_scope='independent_final_geometry_cut_k_checks',
                independent_auxiliary_reference=True,source_structure=entry['source_provenance'])
            energies[phase]=row
        except (OSError,ValueError,KeyError) as exc:issues[phase]=str(exc)
    rows=[reaction_witness(reaction,energies) for reaction in config['reactions']]
    report=dict(job_id=os.environ['SLURM_JOB_ID'],created_utc=datetime.now(timezone.utc).isoformat(),
        configuration_sha256=sha(ROOT/'config/Li_contact_reactions_v2.json'),executed_source_snapshots=executed_sources,energies=energies,reactions=rows,
        missing_or_failed=issues,all_reactions_evaluated=all(r['delta_E_eV_reaction'] is not None for r in rows),
        candidate_pool_complete=False,full_interface_stability_validated=False,
        note='Reaction stoichiometry combines independently computed bulk energies. This is not a generated multiphase structure, elastic tensor, or transport label.')
    out=ROOT/'reports'/('Li_contact_witnesses_v4_job_'+os.environ['SLURM_JOB_ID']+'.json')
    out.write_text(json.dumps(report,indent=2,allow_nan=False));(ROOT/'reports/Li_contact_witnesses_v4.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(dict(report=str(out),reactions=[dict(id=r['id'],status=r['status'],delta_E_eV_reaction=r['delta_E_eV_reaction'],missing=r['missing']) for r in rows])))


if __name__=='__main__':main()
