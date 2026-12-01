"""0 K balanced bulk reaction energies; no kinetic or free-energy claim."""
from pathlib import Path
import json
import os
import re
import hashlib
from datetime import datetime,timezone

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def formula_counts(formula):
    tokens=re.findall(r'([A-Z][a-z]?)(\d*)',formula)
    if ''.join(el+n for el,n in tokens)!=formula: raise ValueError('Unsupported formula '+formula)
    return {el:int(n or 1) for el,n in tokens}

def balance(reaction):
    total={}
    for side,sign in [('reactants',-1),('products',1)]:
        for f,nu in reaction[side].items():
            for el,n in formula_counts(f).items():total[el]=total.get(el,0)+sign*nu*n
    if any(total.values()):raise ValueError('Unbalanced reaction '+reaction['id'])

def main():
    if not os.getenv('SLURM_JOB_ID'): raise RuntimeError('Slurm allocation required')
    config=json.loads((ROOT/'config/Li_contact_reactions.json').read_text())
    entries=json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())
    energies={};issues={}
    for entry in entries:
        phase=entry['phase']; d=ROOT/'campaigns/bulk_pilot_v1'/phase
        try:
            conv=json.loads((d/'convergence.json').read_text())
            relax=json.loads((d/'relax/completed.json').read_text())
            if not conv['accepted']:raise ValueError('convergence_gate_not_passed')
            if relax['max_force_eV_A']>.012:raise ValueError('force_gate_not_passed')
            if max(abs(v) for row in relax['stress_GPa'] for v in row)>.1:raise ValueError('stress_gate_not_passed')
            atoms=sum(formula_counts(phase).values())
            units=entry['input_atoms']/atoms
            if abs(round(units)-units)>1e-8:raise ValueError('noninteger_formula_units')
            energies[phase]=dict(energy_eV_formula=relax['energy_eV']/units,
                formula_units_per_cell=int(round(units)),atoms_per_formula=atoms,
                ENCUT_stage=conv['chosen'],method=entry['method'],
                paw_sha256={item['species']:item['sha256'] for item in json.loads((d/'paw_metadata.json').read_text())},
                source_vasprun_sha256=hashlib.sha256((d/'relax/vasprun.xml').read_bytes()).hexdigest(),
                source_completed_sha256=hashlib.sha256((d/'relax/completed.json').read_bytes()).hexdigest())
        except (OSError,ValueError,KeyError) as exc:issues[phase]=str(exc)
    rows=[]
    for reaction in config['reactions']:
        balance(reaction)
        required=set(reaction['reactants'])|set(reaction['products'])
        missing=sorted(required-set(energies))
        if missing:
            rows.append(dict(**reaction,status='missing_validated_bulk_energy',missing=missing));continue
        methods={energies[x]['method'] for x in required}
        if len(methods)!=1:raise ValueError('Inconsistent PAW/XC protocol')
        paw_hashes={}
        for phase in required:
            for species,digest in energies[phase]['paw_sha256'].items():
                if species in paw_hashes and paw_hashes[species]!=digest:
                    raise ValueError('Inconsistent actual PAW hash for '+species)
                paw_hashes[species]=digest
        e=sum(nu*energies[f]['energy_eV_formula'] for f,nu in reaction['products'].items())-sum(
            nu*energies[f]['energy_eV_formula'] for f,nu in reaction['reactants'].items())
        numerical_target=sum(nu*energies[f]['atoms_per_formula']*.001 for side in
            ['reactants','products'] for f,nu in reaction[side].items())
        rows.append(dict(**reaction,status='0K_bulk_electronic_energy_screen',
            delta_E_eV_reaction=e,negative_energy_driving_force=bool(e<0),
            summed_numerical_convergence_target_eV=numerical_target,
            total_uncertainty_eV=None,free_energy_eV=None,
            note='No entropy/ZPE, electrolyte solvation, interfacial kinetics or passivation included'))
    out=dict(job_id=os.environ['SLURM_JOB_ID'],created_at_utc=datetime.now(timezone.utc).isoformat(),
        reactions=rows,energies=energies,missing_or_failed=issues,
        full_interface_stability_validated=False)
    (ROOT/'reports'/('Li_contact_reaction_energies_job_'+os.environ['SLURM_JOB_ID']+'.json')).write_text(json.dumps(out,indent=2))
    (ROOT/'reports/Li_contact_reaction_energies.json').write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
