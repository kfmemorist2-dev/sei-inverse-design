"""Chosen balanced reaction energies tied to every actual participant geometry.

These are derived energy differences, not new DFT, hulls or interface labels.
"""
from pathlib import Path
from collections import Counter
import io,json,subprocess,sys,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.vasp import Incar
from crystal_property_ingest import sha,encode
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import paw_signature
from gamma_mesh_contract import unshifted_gamma_mesh
from analyze_Li_contact import formula_counts
from Li_contact_witness_contract import reaction_witness

REPORT='results/Li_contact_witnesses_v4/job_194897/report.json'
AUDIT='results/Li_contact_transferred_raw_audit_v4_for_database/analysis.json'
CATALOG='results/server_bundles/manifest_20261106T004811Z.json'
REMOTE='<HPC_ROOT>/sei_inverse_design/'
LIOH_WITNESS='results/LiH_recovery_audit_20261120/LiOH_reaction_witness.json'
GAMMA_WITNESS='results/gamma_Li3PO4_Li_reduction_witness_v1.json'


def ingest_gamma_witness(connection, root, frames, evidence):
    """Keep the gamma and SG31 parent energies in separate contact observations."""
    from witness_gamma_Li3PO4_reduction import evaluate

    path = root / GAMMA_WITNESS
    result = evaluate(connection)
    if result != json.loads(path.read_bytes()) or not result["negative_reduction_witness"]:
        raise ValueError("The archived gamma witness does not reproduce")
    energies = result["energy_references"]
    parent = energies["Li3PO4"]
    identifiers = dict(
        parent_structure=parent["elastic_parent_geometry_id"],
        exact_gamma_source_XML_sha256=parent["source_XML_sha256"],
    )
    parent_geom, = connection.execute(
        "SELECT structure_json FROM calculation_geometry WHERE id=?", (identifiers["parent_structure"],),
    ).fetchone()
    phase = parent["catalog_phase_id"]
    gamma_frames = dict(frames, Li3PO4=(parent["source_XML_sha256"], json.loads(parent_geom)))
    gamma_evidence = dict(evidence, Li3PO4=dict(
        XML_sha256=parent["source_XML_sha256"], formula_units_per_cell=parent["formula_units_per_cell"],
        actual_energy_eV_formula=parent["energy_eV_formula"], strict_geometry_gate_passed=True,
        actual_force_eV_A=parent["actual_force_eV_A"], actual_stress_component_GPa=parent["actual_stress_component_GPa"],
    ))
    calc = "DFT_DERIVED:Li_reaction:" + result["id"]
    participants = [
        dict(side=side, formula=formula, coefficient=coefficient, geometry_id=f"{calc}:{side}:{formula}")
        for side in ("reactants", "products") for formula, coefficient in result[side].items()
    ]
    for row in participants:
        name = row["formula"]
        if (gamma_evidence[name]["XML_sha256"] != energies[name]["source_XML_sha256"]
                or abs(gamma_evidence[name]["actual_energy_eV_formula"] - energies[name]["energy_eV_formula"]) > 1e-8):
            raise ValueError("Gamma reaction participant differs from the energy replay")
    scope = dict(
        parent_source_family="Li3PO4", polymorph="gamma Pnma", balanced_reactants=result["reactants"],
        balanced_products=result["products"], participants=participants, **identifiers,
        full_interface_stability_validated=False, kinetic_barrier_computed=False,
        final_parent_cutoff_k_convergence_independently_verified=False,
    )
    connection.execute(
        """INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,model_scope_json,
               source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)""",
        (calc, phase, "chosen_Li_reduction_energy_witness",
         encode(dict(method=parent["method"], new_DFT_performed=False)), encode(scope), GAMMA_WITNESS,
         sha(path.read_bytes()), encode(dict(source_references=result["source_references"],
             actual_participant_evidence={row["formula"]: gamma_evidence[row["formula"]] for row in participants}))),
    )
    for row in participants:
        raw_hash, structure = gamma_frames[row["formula"]]
        connection.execute("INSERT INTO calculation_geometry VALUES(?,?,?,?,?)",
                           (row["geometry_id"], calc, row["side"] + ":" + row["formula"], raw_hash, encode(structure)))
    anchor = next(row["geometry_id"] for row in participants if row["formula"] == "Li3PO4")
    connection.execute(
        "INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)",
        (calc + ":delta_E_eV_reaction", calc, anchor, "chosen_Li_reduction_energy", encode(result["delta_E_eV_reaction"]),
         "eV_per_balanced_reaction", "raw_verified_chosen_0K_route_only_no_full_hull_or_interface_stability",
         encode(dict(raw_reaction_witness=result)), 0),
    )
    return dict(calculation_id=calc, phase=phase, observations=1, actual_participant_geometries=len(participants),
                new_DFT_performed=False, source_audit=GAMMA_WITNESS)


def ingest_LiOH_witness(connection, root, frames, evidence):
    """Bind the new witness to archived neutral LiOH and LiH and the replayed Li/O references."""
    path = root/LIOH_WITNESS
    witness = json.loads(path.read_bytes())
    for member, digest in witness['source_references'].items():
        if sha((root/member).read_bytes()) != digest:
            raise ValueError('LiOH witness reference changed: '+member)
    energies = witness['energy_references']
    definition = dict(id='LiOH_on_Li_to_Li2O_LiH', reactants={'LiOH':1,'Li':2},
                      products={'Li2O':1,'LiH':1}, must_use_strict_geometry=True)
    reaction = reaction_witness(definition, energies)
    if any(witness[k] != value for k,value in reaction.items()) or reaction['delta_E_eV_reaction'] is None:
        raise ValueError('LiOH witness no longer reproduces')

    from audit_closed_level1_GPU_case_v1 import audit_case
    hydroxide_folder = root/'results/crystal_Level1_raw_audits/LiOH_COD9008958/job_195114'
    hydroxide = audit_case(root, hydroxide_folder/'collection_receipt.json')
    hydride = json.loads((path.parent/'audit.json').read_bytes())
    if not hydroxide['raw_level1_parent_and_controls_audit_passed'] or not hydride['accepted_as_bulk_reference']:
        raise ValueError('Accepted LiOH and LiH references required')
    receipt = hydroxide['source_archive_receipt']
    with zipfile.ZipFile(root/receipt['local_file']) as archive:
        hydroxide_xml = archive.read(hydroxide['actual_final_static_XML_member'])
    hydride_claim = json.loads((path.parent/'claim.json').read_bytes())
    hydride_archive = path.parent/'public_raw.zip'
    hydride_receipt = hydride_claim['raw_archive']
    if (hydride_archive.stat().st_size != hydride_receipt['bytes']
            or sha(hydride_archive.read_bytes()) != hydride_receipt['sha256']
            or hydride_receipt['sha256'] != hydride['source_archive_sha256']):
        raise ValueError('LiH archive identity differs')
    with zipfile.ZipFile(hydride_archive) as archive:
        hydride_xml = archive.read('campaigns/LiH_residual_stress_recovery_GPU_20261117/LiH_rocksalt/job_196945/final_static/vasprun.xml')
    for phase, xml, expected in (('LiOH',hydroxide_xml,hydroxide['actual_final_static_XML_sha256']),
                                  ('LiH',hydride_xml,hydride['parent']['XML_sha256'])):
        if sha(xml) != expected:
            raise ValueError('LiOH/LiH source XML differs')
        atoms = read(io.BytesIO(xml),format='vasp-xml')
        formula = formula_counts(phase)
        units = len(atoms)//sum(formula.values())
        with tempfile.TemporaryDirectory() as tmp:
            leaf = Path(tmp)
            (leaf/'vasprun.xml').write_bytes(xml)
            raw = charge_and_result(leaf)
        if (not units or Counter(atoms.get_chemical_symbols()) != {k:n*units for k,n in formula.items()}
                or raw['charge_e'] != 0 or abs(raw['energy_eV']/units-energies[phase]['energy_eV_formula'])>1e-8
                or np.linalg.norm(raw['forces_eV_A'],axis=1).max()>.005
                or abs(raw['stress_VASP_kbar']).max()*.1>.05):
            raise ValueError('LiOH/LiH formula-normalized energy differs')
        frames[phase] = (expected,AseAtomsAdaptor.get_structure(atoms).as_dict())
        evidence[phase] = dict(XML_sha256=expected,formula_units_per_cell=units,
                               actual_energy_eV_formula=raw['energy_eV']/units)
    for phase in ('Li','Li2O'):
        if abs(evidence[phase]['actual_energy_eV_formula']-energies[phase]['energy_eV_formula'])>1e-8:
            raise ValueError('Li/Li2O replay differs from witness')
    calc = 'DFT_DERIVED:Li_reaction:'+definition['id']
    participants = [dict(side=side,formula=phase,coefficient=coefficient,
                         geometry_id=f'{calc}:{side}:{phase}')
                    for side in ('reactants','products') for phase,coefficient in definition[side].items()]
    digest = sha(path.read_bytes())
    scope = dict(parent_source_family='LiOH',balanced_reactants=definition['reactants'],
                 balanced_products=definition['products'],participants=participants,
                 full_interface_stability_validated=False,kinetic_barrier_computed=False)
    connection.execute('INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)',
        (calc,hydroxide['material_id'],'chosen_Li_reduction_energy_witness',
         encode(dict(method='PBE_PAW54_scalar_relativistic_no_SOC',new_DFT_performed=False)),encode(scope),
         LIOH_WITNESS,digest,encode(dict(source_references=witness['source_references'],
                actual_participant_evidence={p['formula']:evidence[p['formula']] for p in participants}))))
    for participant in participants:
        xml_hash, structure = frames[participant['formula']]
        connection.execute('INSERT INTO calculation_geometry VALUES(?,?,?,?,?)',
            (participant['geometry_id'],calc,participant['side']+':'+participant['formula'],xml_hash,encode(structure)))
    anchor = next(p['geometry_id'] for p in participants if p['formula']=='LiOH')
    connection.execute('INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)',
        (calc+':delta_E_eV_reaction',calc,anchor,'chosen_Li_reduction_energy',encode(reaction['delta_E_eV_reaction']),
         'eV_per_balanced_reaction','raw_verified_chosen_0K_route_only_no_full_hull_or_interface_stability',
         encode(dict(raw_reaction_witness=reaction)),0))
    return dict(calculation_id=calc,phase='LiOH',observations=1,actual_participant_geometries=4,
                new_DFT_performed=False,source_audit=LIOH_WITNESS)

def ingest_contact_witnesses(connection,root,seeds,source_to_id):
    audit_path=root/AUDIT;saved=json.loads(audit_path.read_bytes())
    report=json.loads((root/REPORT).read_bytes())
    if not saved['transferred_raw_audit_passed'] or saved['source_report_sha256']!=sha((root/REPORT).read_bytes()):
        raise ValueError('Actual transferred contact source required')
    # Reexecute the existing raw audit, including actual C/Li3P controls.
    with tempfile.TemporaryDirectory(dir=root/'results',prefix='contact_raw_reaudit_tmp_') as tmp:
        output=Path(tmp)/'reaudit'
        subprocess.run([sys.executable,str(root/'scripts/audit_Li_contact_archives.py'),
                        '--manifest',str(root/CATALOG),'--report',str(root/REPORT),
                        '--output',str(output)],check=True,stdout=subprocess.PIPE)
        if json.loads((output/'analysis.json').read_bytes())!=saved:
            raise ValueError('Original raw contact audit cannot be reconstructed')
    archives={};index={};frames={};evidence={}
    try:
        for entry in saved['source_archives']:
            path=root/'results/server_bundles'/entry['file']
            if path.stat().st_size!=entry['bytes'] or sha(path.read_bytes())!=entry['sha256']:
                raise ValueError('Contact archive identity differs')
            z=zipfile.ZipFile(path);archives[entry['file']]=z
            for name in z.namelist():index.setdefault(name,[]).append(entry['file'])
        def payload(name):
            values=[archives[f].read(name) for f in index.get(name,[])]
            if not values or len({sha(v) for v in values})!=1:
                raise ValueError('Missing or ambiguous actual contact source: '+name)
            return values[0]
        for phase,row in report['energies'].items():
            if not row['source_directory'].startswith(REMOTE):raise ValueError('Unexpected source root')
            prefix=row['source_directory'][len(REMOTE):]+'/'
            xml=payload(prefix+'vasprun.xml');inc_bytes=payload(prefix+'INCAR');tree=ET.fromstring(xml)
            if sha(xml)!=row['source_XML_sha256']:raise ValueError('Actual participant XML differs')
            with tempfile.TemporaryDirectory() as tmp:
                leaf=Path(tmp);(leaf/'vasprun.xml').write_bytes(xml);q=charge_and_result(leaf)
            atoms=read(io.BytesIO(xml),format='vasp-xml');units=row['formula_units_per_cell']
            if not isinstance(units,int) or units<=0 or Counter(atoms.get_chemical_symbols())!={k:int(n*units) for k,n in formula_counts(row['chemical_formula']).items()}:
                raise ValueError('Actual participant formula normalization differs')
            def parameter(key):
                node=tree.find("parameters//i[@name='"+key+"']")
                if node is None:raise ValueError('Actual participant parameter absent: '+key)
                return node.text.strip()
            if parameter('GGA').upper()!='PE' or int(parameter('ISPIN'))!=1 or any(parameter(k).upper() not in ['F','FALSE','.FALSE.'] for k in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']):
                raise ValueError('Actual participant Hamiltonian differs')
            inc=Incar.from_str(inc_bytes.decode());mesh=unshifted_gamma_mesh(payload(prefix+'KPOINTS').decode())
            if float(parameter('ENMAX'))!=inc['ENCUT'] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=mesh:
                raise ValueError('Participant actual precision/input mismatch')
            force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=float(abs(q['stress_VASP_kbar']).max()*.1)
            if q['charge_e']!=0 or q['NELECT']!=row['actual_NELECT'] or not np.isfinite([q['energy_eV'],force,stress]).all() or abs(q['energy_eV']/units-row['energy_eV_formula'])>1e-8:
                raise ValueError('Actual participant quantum energy differs')
            if (force<=.005 and stress<=.05)!=row['strict_geometry_gate_passed'] or (force<=.012 and stress<=.1)!=row['energy_reference_accepted']:
                raise ValueError('Participant original/strict geometry scope differs')
            signature=paw_signature(xml)
            paw_prefix=('campaigns/carbon_contact_reference_DFT_v1/C_diamond' if phase=='C_diamond' else 'campaigns/contact_reference_DFT_v1/Li3P' if phase=='Li3P' else 'campaigns/bulk_pilot_v1/'+phase)
            paw=json.loads(payload(paw_prefix+'/paw_metadata.json'))
            if {p['species']:p['sha256'] for p in paw}!=row['paw_sha256'] or [p['titel'] for p in paw]!=[p['pseudopotential'] for p in signature]:
                raise ValueError('Actual XML PAW signature differs from hashed reference metadata')
            if b'General timing and accounting' not in payload(prefix+'OUTCAR'):
                raise ValueError('Actual participant normal termination absent')
            backend='unidentified_historical_backend'
            if prefix+'GPU_backend.json' in index:
                gpu=json.loads(payload(prefix+'GPU_backend.json'))
                if gpu['CPU_fallback_allowed'] or b'OpenACC runtime initialized' not in payload(prefix+'vasp.stdout'):
                    raise ValueError('Claimed GPU participant lacks actual GPU runtime')
                backend='recorded_GPU'
            elif prefix+'mpi_allocation.json' in index:backend='recorded_legacy_MPI'
            frames[phase]=(sha(xml),AseAtomsAdaptor.get_structure(atoms).as_dict())
            evidence[phase]=dict(phase=phase,formula=row['chemical_formula'],source_directory=row['source_directory'],XML_sha256=sha(xml),INCAR_sha256=sha(inc_bytes),formula_units_per_cell=units,actual_energy_eV_formula=q['energy_eV']/units,actual_NELECT=q['NELECT'],actual_charge_e=0,actual_force_eV_A=force,actual_stress_component_GPa=stress,strict_geometry_gate_passed=row['strict_geometry_gate_passed'],actual_XML_PAW_signature=signature,PAW_sha256=row['paw_sha256'],actual_ENCUT_eV=inc['ENCUT'],actual_kmesh=mesh,historical_backend_scope=backend)
        config=json.loads((root/'config/Li_contact_reactions_v2.json').read_bytes());imported=[]
        for definition,prior in zip(config['reactions'],saved['reactions']):
            reaction=reaction_witness(definition,report['energies'])
            if reaction!=prior or reaction['delta_E_eV_reaction'] is None:raise ValueError('Actual balanced reaction reconstruction differs')
            calc='DFT_DERIVED:Li_reaction:'+reaction['id'];parent=definition['parent']
            seed=next(s for s in seeds if s['phase']==parent);phase_id=source_to_id[('COD',seed['cod_id'])]
            participants=[]
            for side in ['reactants','products']:
                for formula,coefficient in definition[side].items():
                    phase=definition.get('phase_references',{}).get(formula,formula)
                    participants.append(dict(side=side,formula=formula,coefficient=coefficient,reference_phase=phase,geometry_id=calc+':'+side+':'+phase))
            method=dict(method=config['method'],energy_definition=config['energy_definition'],new_DFT_performed=False,source_conditions=config['conditions'])
            scope=dict(parent_source_family=parent,balanced_reactants=definition['reactants'],balanced_products=definition['products'],participants=participants,must_use_strict_geometry=definition.get('must_use_strict_geometry',False),source_phase_link_is_lineage_only=True,raw_structure_hash_representation='actual participant XML artifact',global_thermodynamic_stability_proven=False,full_interface_stability_validated=False,electronic_passivation_proven=False,kinetic_barrier_computed=False,multiobjective_ranking_admitted=False)
            provenance=dict(source_report=REPORT,source_report_sha256=sha((root/REPORT).read_bytes()),source_raw_audit=AUDIT,source_raw_audit_sha256=sha(audit_path.read_bytes()),source_archives=saved['source_archives'],actual_participant_evidence={p['reference_phase']:evidence[p['reference_phase']] for p in participants},importer_sha256=sha(Path(__file__).read_bytes()))
            connection.execute('INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)',(calc,phase_id,'chosen_Li_reduction_energy_witness',encode(method),encode(scope),AUDIT,sha(audit_path.read_bytes()),encode(provenance)))
            for participant in participants:
                raw_hash,structure=frames[participant['reference_phase']]
                connection.execute('INSERT INTO calculation_geometry VALUES(?,?,?,?,?)',(participant['geometry_id'],calc,participant['side']+':'+participant['reference_phase'],raw_hash,encode(structure)))
            anchor=next(p['geometry_id'] for p in participants if p['side']=='reactants' and p['formula']==parent)
            numerical=dict(raw_reaction_witness=reaction,all_actual_participants_reaudited=True,finite_temperature_or_ZPE_included=False)
            connection.execute('INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)',(calc+':delta_E_eV_reaction',calc,anchor,'chosen_Li_reduction_energy',encode(reaction['delta_E_eV_reaction']),'eV_per_balanced_reaction','raw_verified_chosen_0K_route_only_no_full_hull_or_interface_stability',encode(numerical),0))
            imported.append(dict(calculation_id=calc,phase=parent,observations=1,actual_participant_geometries=len(participants),new_DFT_performed=False,source_audit=AUDIT))
        if (root/GAMMA_WITNESS).is_file():
            imported.append(ingest_gamma_witness(connection, root, frames, evidence))
        if (root/LIOH_WITNESS).is_file():
            imported.append(ingest_LiOH_witness(connection,root,frames,evidence))
        return imported
    finally:
        for archive in archives.values():archive.close()
