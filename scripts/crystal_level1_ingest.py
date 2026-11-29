"""Store Level1 observations at actual final-static geometries, preserving scope."""
from pathlib import Path
import json,tempfile,zipfile
import numpy as np
from ase.io import read
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.vasp import Incar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from crystal_property_ingest import sha,encode
from audit_closed_level1_GPU_case_v1 import audit_case


def ingest_closed_level1(connection,root,requests):
    registry=json.loads((root/'config/job_registry.json').read_text(encoding='utf-8'));imported=[]
    entries=[]
    for audit_file in registry.get('crystal_Level1_closed_raw_audits',{}).values():
        path=root/audit_file;data=json.loads(path.read_bytes());entries.append((data['source_job'],audit_file,data))
    for job,audit_file,audit in sorted(entries):
        path=root/audit_file;executed=path.with_suffix('.executed_analyzer.py')
        if sha(executed.read_bytes())!=audit['analyzer_sha256']:raise ValueError('Original executed Level1 auditor changed')
        receipt_path=path.parent/'collection_receipt.json'
        if audit.get('recovery_campaign')=='sulfate_Level1_8step_isolated_GPU_v2':
            from audit_sulfate_isolated_Level1_v2 import audit as audit_sulfate
            checked=audit_sulfate(receipt_path=receipt_path)
        elif audit.get('recovery_campaign')=='oxalate_Level1_closed_restart_GPU_v3':
            from audit_oxalate_closed_restart_20261118 import audit as audit_oxalate
            checked=audit_oxalate(receipt_path)
        else:
            checked=audit_case(root,receipt_path)
        for key in ['source_case','package_manifest_sha256','raw_level1_parent_and_controls_audit_passed','raw_checks',
                    'initial_cutoff_control','initial_kpoint_control','final_controls','final_reference',
                    'actual_final_static_structure','sampled_electronic_edges','actual_final_static_XML_sha256']:
            if json.loads(encode(checked[key]))!=audit[key]:raise ValueError('Retained Level1 audit differs from actual raw evidence: '+key)
        if not audit['raw_level1_parent_and_controls_audit_passed']:raise ValueError('Unaccepted Level1 parent')
        phase_id=audit['material_id']
        if not connection.execute('SELECT id FROM single_phase WHERE id=?',(phase_id,)).fetchone():raise ValueError('Level1 source phase missing from catalog')
        receipt=audit['source_archive_receipt'];archive=root/receipt['local_file']
        with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as tmp:
            xml=z.read(audit['actual_final_static_XML_member']);leaf=Path(tmp)/'vasprun.xml';leaf.write_bytes(xml)
            if sha(xml)!=audit['actual_final_static_XML_sha256']:raise ValueError('Actual final reference XML differs')
            atoms=read(leaf,format='vasp-xml');structure=AseAtomsAdaptor.get_structure(atoms)
            prefix=audit['actual_final_static_XML_member'].rsplit('/',1)[0]+'/'
            incar=dict(Incar.from_str(z.read(prefix+'INCAR').decode()))
        calc=f"DFT:L1:{audit['case']}:job{job}:final_static";geometry=calc+':actual_reference'
        analyzer=SpacegroupAnalyzer(structure,symprec=.01)
        method=dict(XC='PBE',ISPIN=1,actual_INCAR=incar,actual_kmesh=audit['final_reference']['kmesh'],
                    actual_XML_PAW_signature=audit['actual_PAW_signature'],electronic_observation='nonspin integer filling at actual sampled eigenvalues',
                    independent_static_after_two_variable_cell_relaxations=True)
        if checked.get('recovery_campaign'):
            method['variable_cell_recovery_chunks']=checked['bounded_process_count']
            method.pop('independent_static_after_two_variable_cell_relaxations')
        scope=dict(phase=audit['formula'],source_case=audit['case'],charge_e=0,NELECT=audit['source_case']['NELECT'],
                   atoms=len(atoms),source_CIF_lineage_only=True,source_CIF_properties_reassigned=False,
                   actual_relaxed_spacegroup=dict(number=analyzer.get_space_group_number(),symbol=analyzer.get_space_group_symbol(),symprec_A=.01),
                   source_measurement_conditions=audit['source_case']['source_QA']['source_conditions'],**audit['electronic_scope'])
        numerical=dict(initial_cutoff_control=audit['initial_cutoff_control'],initial_kpoint_control=audit['initial_kpoint_control'],
                       final_controls=audit['final_controls'],parent_force_limit_eV_A=.005,parent_stress_component_limit_GPa=.05,
                       actual_parent_force_eV_A=audit['final_reference']['max_force_eV_A'],
                       actual_parent_stress_component_GPa=float(abs(np.asarray(audit['final_reference']['stress_GPa'])).max()),
                       sampled_electronic_edges_at_tested_settings=audit['sampled_electronic_edges'],
                       gap_convergence_admitted=False,full_BZ_gap_verified=False,electronic_insulation_verified=False,
                       full_phonon_stability_verified=False,ionic_conductivity_S_cm=None)
        provenance=dict(source_archive=receipt,source_raw_audit=audit_file,source_raw_audit_sha256=sha(path.read_bytes()),
                        actual_XML_member=audit['actual_final_static_XML_member'],actual_XML_sha256=sha(xml),
                        source_relaxed_parent_CONTCAR_member=audit['actual_relaxed_parent_CONTCAR_member'],
                        source_relaxed_parent_CONTCAR_sha256=audit['actual_relaxed_parent_CONTCAR_sha256'],
                        all_stage_raw_evidence=audit['raw_checks'],raw_final_energy_eV_cell=audit['final_reference']['energy_eV'],
                        importer_sha256=sha(Path(__file__).read_bytes()),new_DFT_performed=False)
        connection.execute('INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)',
                           (calc,phase_id,'neutral_Level1_parent_and_sampled_electronic',encode(method),encode(scope),audit_file,sha(path.read_bytes()),encode(provenance)))
        connection.execute('INSERT INTO calculation_geometry VALUES(?,?,?,?,?)',(geometry,calc,'actual_final_static_reference',sha(xml),encode(structure.as_dict())))
        for key in ['VBM_eV','CBM_eV','integer_filling_indirect_gap_eV']:
            connection.execute('INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)',
                               (calc+':'+key,calc,geometry,key,encode(audit['sampled_electronic_edges']['final_static'][key]),'eV',
                                'Level1_raw_verified_parent_sampled_eigenvalues_only_no_full_gap_phase_or_conductivity_admission',encode(numerical),0))
        request=next(r for r in requests if r['material_id']==phase_id)
        request['Level1_raw_evidence']=dict(audit_path=audit_file,audit_sha256=sha(path.read_bytes()),actual_source_job=job,
                                          actual_calculation_id=calc,scope='Raw-audited parent and sampled electronic observations; elastic/migration/phase-stability work remains')
        request['submission']['runtime_state_requires_refresh']=False
        connection.execute('UPDATE calculation_request SET status=?,request_json=? WHERE single_phase_id=? AND level=1',
                           ('closed_Level1_parent_and_sampled_electronic_raw_audited',encode(request),phase_id))
        imported.append(dict(calculation_id=calc,calculation_type='neutral_Level1_parent_and_sampled_electronic',phase=audit['formula'],
                             observations=3,actual_final_static_XML_sha256=sha(xml),source_audit=audit_file))
    return imported


def index_submitted_native_requests(connection,root):
    """Index submitted Level2 work without fabricating a calculation/result."""
    registry=json.loads((root/'config/job_registry.json').read_text(encoding='utf-8'));indexed=[]
    for key in ['LiCl_Level2_native_GPU_submission','LiOH_Level2_native_GPU_submission']:
        if not registry.get(key):continue
        receipt_path=root/registry[key];receipt=json.loads(receipt_path.read_bytes());package=root/receipt['package'];manifest_path=package/'manifest.json';config=json.loads(manifest_path.read_bytes());meta=config['metadata']
        if sha(manifest_path.read_bytes())!=receipt['package_manifest_sha256'] or meta['parent_CONTCAR_sha256']!=receipt['actual_parent_CONTCAR_sha256']:raise ValueError('Submitted Level2 native package differs')
        for name,digest in config['files'].items():
            if sha((package/name).read_bytes())!=digest:raise ValueError('Submitted native input/helper differs')
        source_path=root/meta['source_Level1_raw_audit'];audit=json.loads(source_path.read_bytes())
        if sha(source_path.read_bytes())!=meta['source_Level1_raw_audit_sha256'] or not audit['raw_level1_parent_and_controls_audit_passed']:raise ValueError('Independent source Level1 admission missing')
        calc=f"DFT:L1:{audit['case']}:job{audit['source_job']}:final_static";geometry=calc+':actual_reference'
        row=connection.execute('SELECT raw_structure_sha256 FROM calculation_geometry WHERE id=? AND calculation_id=?',(geometry,calc)).fetchone()
        if row is None or row[0]!=meta['source_final_static_XML_sha256']:raise ValueError('Level2 request not bound to the actual admitted reference geometry')
        ident=audit['material_id']+':L2_native_elastic:job'+str(receipt['Slurm_job'])
        request=dict(kind='native_relaxed_ion_elasticity_four_numerical_controls',submission_receipt=registry[key],submission_receipt_sha256=sha(receipt_path.read_bytes()),
                     Slurm_job=receipt['Slurm_job'],package=receipt['package'],package_manifest_sha256=receipt['package_manifest_sha256'],
                     actual_reference_geometry_id=geometry,actual_parent_CONTCAR_sha256=meta['parent_CONTCAR_sha256'],
                     source_Level1_raw_audit=meta['source_Level1_raw_audit'],workflow=config['workflow'],records=config['records'],
                     source_parent_reoptimized=False,host_specific_native_certificate_required=True,runtime_state_requires_refresh=True,
                     elastic_properties_calculated=False,elastic_properties_admitted=False,multiobjective_ranking_admitted=False)
        request_status='submitted_GPU_Slurm_runtime_requires_refresh'
        if meta['case']=='LiOH_COD9008958' and registry.get('LiOH_native_elastic_rejection_diagnostic'):
            diagnostic_path=root/registry['LiOH_native_elastic_rejection_diagnostic'];diagnostic=json.loads(diagnostic_path.read_bytes())
            raw_path=root/diagnostic['source_raw_audit'];raw=json.loads(raw_path.read_bytes())
            if diagnostic['source_job']!=receipt['Slurm_job'] or sha(raw_path.read_bytes())!=diagnostic['source_raw_audit_sha256'] or not raw['raw_native_outputs_verified'] or raw['numerical_elastic_QA_passed'] or not diagnostic['all_four_settings_Born_unstable']:raise ValueError('Rejected LiOH raw identity differs')
            request.update(runtime_state_requires_refresh=False,elastic_tensor_calculated=True,elastic_properties_admitted=False,source_closed_raw_audit=diagnostic['source_raw_audit'],Born_positive_definite=False,stability_rejection_diagnostic=registry['LiOH_native_elastic_rejection_diagnostic'])
            request_status='closed_native_elastic_Born_unstable_no_moduli_admission'
        connection.execute('INSERT INTO calculation_request VALUES(?,?,?,?,?)',(ident,audit['material_id'],2,request_status,encode(request)))
        indexed.append(ident)
    return indexed


def index_submitted_level1_recoveries(connection,root,requests):
    """Keep the existing Level1 request's failed/recovery attempts traceable, without labels."""
    registry=json.loads((root/'config/job_registry.json').read_text(encoding='utf-8'));indexed=[]
    key='oxalate_Level1_chunked_GPU_submission'
    if not registry.get(key):return indexed
    receipt_path=root/registry[key];receipt=json.loads(receipt_path.read_bytes());package=root/receipt['package'];manifest=package/'manifest.json';config=json.loads(manifest.read_bytes())
    if sha(manifest.read_bytes())!=receipt['package_manifest_sha256'] or config['failed_source_job']!=receipt['failed_source_job'] or config['restart_seed_CONTCAR_sha256']!=receipt['restart_seed_CONTCAR_sha256']:raise ValueError('Submitted Level1 recovery identity differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen recovery input/helper differs')
    source_path=root/receipt['source_closed_scans_audit'];source=json.loads(source_path.read_bytes())
    if sha(source_path.read_bytes())!=receipt['source_closed_scans_audit_sha256'] or not source['actual_six_closed_scans_raw_audited'] or not source['independent_restart_seed_only']:raise ValueError('Accepted source scans/seed provenance missing')
    request=next(r for r in requests if r['material_id']==config['source_case']['material_id'])
    closed=request.get('Level1_raw_evidence',{}).get('actual_source_job')==receipt['Slurm_job']
    request['submission'].update(runtime_state_requires_refresh=False,original_attempt_outcome='FAILED',original_failed_actual_job=receipt['failed_source_job'])
    request['recovery_submission']=dict(receipt=registry[key],receipt_sha256=sha(receipt_path.read_bytes()),Slurm_job=receipt['Slurm_job'],package=receipt['package'],package_manifest_sha256=receipt['package_manifest_sha256'],restart_seed_CONTCAR_sha256=receipt['restart_seed_CONTCAR_sha256'],source_closed_scans_audit=receipt['source_closed_scans_audit'],inherited_closed_scans_recomputed=False,ionic_steps_per_process=20,actual_new_memory_validation_pending=not closed,runtime_state_requires_refresh=not closed,parent_and_electronic_raw_audited=closed)
    latest=request.get('Level1_raw_evidence')
    if latest and not closed:
        audit_path=root/latest['audit_path'];audit_bytes=audit_path.read_bytes();audit=json.loads(audit_bytes)
        saved=connection.execute('SELECT single_phase_id,source_audit_sha256 FROM calculation_record WHERE id=?',
                                 (latest['actual_calculation_id'],)).fetchone()
        if (saved!=(request['material_id'],latest['audit_sha256']) or sha(audit_bytes)!=latest['audit_sha256']
                or audit['material_id']!=request['material_id'] or audit['source_job']!=latest['actual_source_job']
                or audit.get('recovery_campaign')!='oxalate_Level1_closed_restart_GPU_v3'
                or not audit['raw_level1_parent_and_controls_audit_passed']):
            raise ValueError('The later oxalate recovery is not bound to the ingested raw audit')
        request['recovery_submission'].update(runtime_state_requires_refresh=False,actual_new_memory_validation_pending=False,
                                              superseded_by_audited_job=latest['actual_source_job'])
        closed=True
    status='closed_Level1_parent_and_sampled_electronic_raw_audited' if closed else 'recovery_submitted_GPU_Slurm_runtime_requires_refresh'
    connection.execute('UPDATE calculation_request SET status=?,request_json=? WHERE single_phase_id=? AND level=1',(status,encode(request),request['material_id']))
    indexed.append(request['material_id'])
    return indexed


def index_submitted_sulfate_recovery(connection,root,requests):
    """Record normal source closure without mislabeling its unconverged parent as accepted."""
    registry=json.loads((root/'config/job_registry.json').read_text(encoding='utf-8'));key='sulfate_Level1_chunked_GPU_submission_v1'
    if not registry.get(key):return []
    receipt_path=root/registry[key];receipt=json.loads(receipt_path.read_bytes());package=root/receipt['package'];config=json.loads((package/'manifest.json').read_bytes())
    if sha((package/'manifest.json').read_bytes())!=receipt['package_manifest_sha256'] or config['source_job']!=195006 or receipt['source_job']!=195006 or config['restart_seed_CONTCAR_sha256']!=receipt['restart_seed_CONTCAR_sha256']:raise ValueError('Submitted sulfate recovery identity differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen sulfate recovery input differs')
    source_path=root/receipt['source_closed_stages_audit'];source=json.loads(source_path.read_bytes())
    if sha(source_path.read_bytes())!=receipt['source_closed_stages_audit_sha256'] or source['source_snapshot_stage']!='parent_requires_further_relaxation' or not source['source_terminal_scheduler_state_independently_verified'] or source['actual_closed_static_scan_count']!=5 or source['actual_closed_relaxation_count']!=2 or not source['independent_restart_seed_only']:raise ValueError('Sulfate recovery source lineage not independently audited')
    request=next(r for r in requests if r['material_id']==config['source_case']['material_id']);closed=request.get('Level1_raw_evidence',{}).get('actual_source_job')==receipt['Slurm_job']
    request['submission'].update(runtime_state_requires_refresh=False,original_attempt_outcome='COMPLETED_parent_requires_further_relaxation',original_source_actual_job=195006,original_source_parent_admitted=False)
    request['recovery_submission']=dict(receipt=registry[key],receipt_sha256=sha(receipt_path.read_bytes()),Slurm_job=receipt['Slurm_job'],package=receipt['package'],package_manifest_sha256=receipt['package_manifest_sha256'],
        restart_seed_CONTCAR_sha256=receipt['restart_seed_CONTCAR_sha256'],source_closed_stages_audit=receipt['source_closed_stages_audit'],inherited_five_closed_scans_recomputed=False,
        ionic_steps_per_process=8,actual_new_memory_validation_pending=not closed,runtime_state_requires_refresh=not closed,parent_and_electronic_raw_audited=closed)
    latest=request.get('Level1_raw_evidence',{})
    isolated_path=registry.get('node_OOM_isolated_recovery_submissions')
    if isolated_path:
        rows=json.loads((root/isolated_path).read_bytes())['jobs']
        isolated=next(r for r in rows if r['material']=='sulfate')
        if latest.get('actual_source_job')==isolated['Slurm_job']:
            request['recovery_submission'].update(runtime_state_requires_refresh=False,actual_new_memory_validation_pending=False)
            request['isolated_recovery_submission']=dict(isolated,receipt=isolated_path,parent_and_electronic_raw_audited=True)
            closed=True
    connection.execute('UPDATE calculation_request SET status=?,request_json=? WHERE single_phase_id=? AND level=1',
        ('closed_Level1_parent_and_sampled_electronic_raw_audited' if closed else 'recovery_submitted_GPU_Slurm_runtime_requires_refresh',encode(request),request['material_id']))
    return [request['material_id']]
