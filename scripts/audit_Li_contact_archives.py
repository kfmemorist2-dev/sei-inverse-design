"""Reconstruct restricted contact witnesses from transferred raw archives, offline."""
from collections import Counter
from pathlib import Path
import hashlib
import argparse
import json
import tempfile
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from pymatgen.io.vasp import Incar
from analyze_Li_contact import formula_counts
from analyze_Li_contact_v3 import require_actual_method
from Li_contact_witness_contract import reaction_witness
from periodic_DFT_contract import compare_static,verify_static_control_settings
from queue_dedicated_DFT_parity import charge_and_result

ROOT=Path(__file__).resolve().parents[1]
REMOTE='<HPC_ROOT>/sei_inverse_design/'

def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--manifest',default='results/server_bundles/manifest_20261105T235904Z.json')
    parser.add_argument('--report',default='results/Li_contact_witnesses_v3/latest.json')
    parser.add_argument('--output',default='results/Li_contact_transferred_raw_audit_v1');args=parser.parse_args()
    manifest_path=ROOT/args.manifest
    report_path=ROOT/args.report
    original=json.loads(report_path.read_text());catalog=json.loads(manifest_path.read_text())
    archives={};index={};evidence=[]
    try:
        for row in catalog['archives']:
            path=manifest_path.parent/row['file'];z=zipfile.ZipFile(path);archives[row['file']]=(z,row,path)
            for name in z.namelist():index.setdefault(name,[]).append(row['file'])
        verified=set()
        def payload(name):
            options=index.get(name,[])
            if not options:raise ValueError('Missing archived source '+name)
            values=[]
            for filename in options:
                z,row,path=archives[filename]
                if filename not in verified:
                    if path.stat().st_size!=row['bytes'] or sha(path.read_bytes())!=row['sha256']:raise ValueError('Archive fingerprint differs')
                    verified.add(filename);evidence.append(row)
                values.append(z.read(name))
            if len({sha(value) for value in values})!=1:raise ValueError('Conflicting closed archived source '+name)
            return values[0]
        def raw_stage(prefix):
            with tempfile.TemporaryDirectory() as tmp:
                folder=Path(tmp)
                for name in ['vasprun.xml','INCAR']:(folder/name).write_bytes(payload(prefix+'/'+name))
                require_actual_method(folder);actual=charge_and_result(folder)
                tree=ET.parse(folder/'vasprun.xml').getroot()
                species=[rc.find('c').text.strip() for rc in tree.findall("atominfo/array[@name='atoms']/set/rc")]
                if len(species)!=len(actual['forces_eV_A']):raise ValueError('Missing explicit XML atom identities')
                if actual['charge_e']!=0:raise ValueError('Charged bulk energy cannot be admitted')
                actual['stress_VASP_compressive_GPa']=actual['stress_VASP_kbar']*.1
                actual['XML_sha256']=sha((folder/'vasprun.xml').read_bytes());actual['composition']=Counter(species)
                incar=Incar.from_file(folder/'INCAR');mesh=payload(prefix+'/KPOINTS').decode().splitlines()
                if mesh[1].strip()!='0':raise ValueError('Automatic numerical control mesh required')
                grid=[int(v) for v in mesh[3].split()];offset=[float(v) for v in mesh[4].split()] if len(mesh)>4 and mesh[4].strip() else [0.,0.,0.]
                actual['settings']=dict(INCAR=dict(incar),kmesh=grid,gamma_centered=mesh[2].strip().lower().startswith('g'),offset=offset)
                xml_input_cutoff=float(tree.find("incar/i[@name='ENCUT']").text)
                xml_basis_cutoff=float(tree.find("parameters//i[@name='ENMAX']").text)
                if max(abs(xml_input_cutoff-incar['ENCUT']),abs(xml_basis_cutoff-incar['ENCUT']))>1e-8:raise ValueError('Executed XML/input cutoff differs')
                return actual
        energies={};raw_rows=[]
        for phase,saved in original['energies'].items():
            if not saved['source_directory'].startswith(REMOTE):raise ValueError('Unexpected source directory')
            prefix=saved['source_directory'][len(REMOTE):];raw=raw_stage(prefix)
            if raw['XML_sha256']!=saved['source_XML_sha256'] or sha(payload(prefix+'/completed.json'))!=saved['source_completed_sha256']:raise ValueError('Energy source/report fingerprint differs')
            units=saved['formula_units_per_cell']
            expected={k:int(v*units) for k,v in formula_counts(saved['chemical_formula']).items()}
            if dict(raw['composition'])!=expected:raise ValueError('Actual elemental composition differs')
            energy=raw['energy_eV']/units;force=float(np.linalg.norm(raw['forces_eV_A'],axis=1).max());stress=float(np.max(np.abs(raw['stress_VASP_kbar']))*.1)
            if abs(energy-saved['energy_eV_formula'])>1e-8 or abs(force-saved['actual_force_eV_A'])>1e-8 or abs(stress-saved['actual_stress_component_GPa'])>1e-8:raise ValueError('Actual energy/geometry metrics differ')
            paw_prefix=('campaigns/carbon_contact_reference_DFT_v1/C_diamond' if phase=='C_diamond' else
                'campaigns/contact_reference_DFT_v1/Li3P' if phase=='Li3P' else 'campaigns/bulk_pilot_v1/'+phase)
            paw=json.loads(payload(paw_prefix+'/paw_metadata.json'))
            if {r['species']:r['sha256'] for r in paw}!=saved['paw_sha256']:raise ValueError('Archived PAW metadata differs')
            energies[phase]=dict(saved,energy_eV_formula=energy,strict_geometry_gate_passed=force<=.005 and stress<=.05)
            raw_rows.append(dict(phase=phase,source_directory=prefix,actual_composition=expected,formula_units=units,
                energy_eV_formula=energy,force_eV_A=force,stress_GPa=stress,source_XML_sha256=raw['XML_sha256']))
        # The auxiliary carbon acceptance must survive actual final-geometry
        # cutoff/k checks as well; a worker acceptance flag is insufficient.
        carbon_prefix='campaigns/carbon_contact_reference_DFT_v1/C_diamond'
        carbon=json.loads(payload(carbon_prefix+'/result.json'))
        reference=raw_stage(carbon_prefix+'/final_reference');checks=[];carbon_points=[]
        fixed=payload(carbon_prefix+'/strict_relax/CONTCAR')
        for name in ['final_reference','final_cutoff_check','final_kpoint_check']:
            if payload(carbon_prefix+'/'+name+'/POSCAR')!=fixed:raise ValueError('Auxiliary convergence geometry differs')
            raw=raw_stage(carbon_prefix+'/'+name)
            source=next(r for r in carbon['results'] if r['name']==name)
            if raw['XML_sha256']!=source['XML_sha256'] or raw['composition']!=reference['composition'] or raw['NELECT']!=reference['NELECT']:raise ValueError('Auxiliary control source differs')
            if raw['settings']['INCAR']['ENCUT']!=source['ENCUT_eV'] or raw['settings']['kmesh']!=source['kmesh']:raise ValueError('Reported auxiliary settings differ from inputs')
            carbon_points.append(raw['settings'])
            if name!='final_reference':checks.append(dict(name=name,**compare_static(reference,raw,dict(energy_eV_atom=.001,stress_GPa=.05,force_difference_eV_A=.01))))
        if not all(r['accepted'] for r in checks):raise ValueError('Actual auxiliary carbon convergence failed')
        carbon_settings=verify_static_control_settings(*carbon_points)
        phosphide_checks=[]
        if 'Li3P' in energies:
            saved=energies['Li3P']
            if not saved.get('continued_auxiliary_reference'):raise ValueError('Expected explicit phosphide continuation')
            work=saved['source_directory'][len(REMOTE):].split('/iteration_')[0]
            accepted_payload=payload(work+'/result.json');accepted=json.loads(accepted_payload)
            if sha(accepted_payload)!=saved['source_acceptance_report_sha256']:raise ValueError('Phosphide acceptance source differs')
            original_payload=payload('campaigns/contact_reference_DFT_v1/Li3P/result.json')
            if sha(original_payload)!=accepted['original_rejected_report_sha256'] or json.loads(original_payload)['energy_reference_accepted']:raise ValueError('Rejected phosphide lineage differs')
            if {r['species']:r['sha256'] for r in accepted['PAW_metadata']}!=saved['paw_sha256']:raise ValueError('Continued phosphide PAW metadata differs')
            points=[];fixed=payload(work+f"/iteration_{accepted['iteration']:03d}/relax/CONTCAR")
            for control in accepted['results']:
                prefix=work+'/'+control['relative_directory'];raw=raw_stage(prefix)
                if payload(prefix+'/POSCAR')!=fixed or raw['XML_sha256']!=control['XML_sha256'] or raw['NELECT']!=28:raise ValueError('Phosphide frozen-geometry control differs')
                if raw['settings']['INCAR']['ENCUT']!=control['ENCUT_eV'] or raw['settings']['kmesh']!=control['kmesh']:raise ValueError('Reported phosphide settings differ from inputs')
                backend=json.loads(payload(prefix+'/GPU_backend.json'))
                if backend['binary_sha256']!='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698' or backend['CPU_fallback_allowed'] or b'OpenACC runtime initialized' not in payload(prefix+'/vasp.stdout'):raise ValueError('Actual auxiliary GPU evidence differs')
                points.append((control['name'],raw))
            if [name for name,_ in points]!=['reference','cutoff','kfine']:raise ValueError('Missing continued phosphide controls')
            phosphide_checks=[dict(name=name,**compare_static(points[0][1],raw,dict(energy_eV_atom=.001,stress_GPa=.05,force_difference_eV_A=.01))) for name,raw in points[1:]]
            if not all(r['accepted'] for r in phosphide_checks):raise ValueError('Actual phosphide convergence failed')
            phosphide_settings=verify_static_control_settings(*[r['settings'] for _,r in points])
        config_path=ROOT/'config/Li_contact_reactions_v2.json';config=json.loads(config_path.read_text())
        if sha(config_path.read_bytes())!=original['configuration_sha256']:raise ValueError('Reaction definitions changed')
        reactions=[reaction_witness(row,energies) for row in config['reactions']]
        for actual,saved in zip(reactions,original['reactions']):
            if actual['id']!=saved['id'] or actual['delta_E_eV_reaction']!=saved['delta_E_eV_reaction'] or actual['missing']!=saved['missing']:raise ValueError('Raw reconstructed reaction differs')
        out=ROOT/args.output;out.mkdir(exist_ok=False)
        result=dict(transferred_raw_audit_passed=True,energy_records=raw_rows,carbon_final_cut_k_checks=checks,phosphide_final_cut_k_checks=phosphide_checks,
            carbon_actual_control_settings=carbon_settings,phosphide_actual_control_settings=phosphide_settings if phosphide_checks else None,
            reactions=reactions,source_archives=evidence,source_report_sha256=sha(report_path.read_bytes()),
            full_interface_stability_validated=False,best_material_selected=False,
            limitation='Independent offline reconstruction of chosen 0K PBE reaction routes; accepted original versus strict geometry scope is preserved. Not a phase hull, interfacial kinetic calculation or mixture property.')
        (out/'analysis.json').write_text(json.dumps(result,indent=2));(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
        print(json.dumps(dict(output=str(out.relative_to(ROOT)),phases=len(raw_rows),verified_archives=len(verified),carbon_checks=checks,reactions=[dict(id=r['id'],delta_E_eV_reaction=r['delta_E_eV_reaction']) for r in reactions])))
    finally:
        for z,_,_ in archives.values():z.close()

if __name__=='__main__':main()
