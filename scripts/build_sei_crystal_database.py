"""Build a reproducible SQLite evidence index and screened Level-1 request list."""
from pathlib import Path
from datetime import datetime, timezone
from collections import Counter
import hashlib
import json
import sqlite3
import warnings
import re
from pymatgen.core import Composition
from pymatgen.io.cif import CifParser
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.analysis.structure_matcher import StructureMatcher
from acquire_sei_crystal_catalog import targets

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/crystal_database_v1'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def dump(value):return json.dumps(value,ensure_ascii=False,allow_nan=False)


def source_conditions(block):
    fields={key:value for key,value in block.items() if key in [
        '_publ_section_title','_chemical_name_common','_chemical_name_systematic',
        '_cell_measurement_temperature','_cell_measurement_pressure',
        '_diffrn_ambient_temperature','_diffrn_ambient_pressure']}
    text=' '.join(str(v) for v in fields.values())
    return dict(raw_CIF_fields=fields,nonambient_text_requires_review=bool(re.search(r'high[ -]pressure|high[ -]temperature|\bGPa\b',text,re.I)),
                ambient_conditions_verified=False,scope='Literal source fields and advisory text flag; missing tags do not imply ambient conditions')


def normalize(path, formula):
    """Preserve disorder and parse failures as quarantine; never fill vacant sites."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        parser=CifParser(path,occupancy_tolerance=1.0)
        # Parse without rescaling overoccupied sites; disordered structures remain disordered.
        structures=parser.parse_structures(primitive=False,check_occu=True)
        conditions=source_conditions(next(iter(parser.as_dict().values())))
    if len(structures)!=1:raise ValueError('Multi-block CIF requires explicit block selection')
    structure=structures[0]
    messages=[str(w.message) for w in caught]
    if not structure.is_ordered or any(abs(sum(site.species.values())-1)>1e-8 for site in structure):
        return dict(status='quarantined_partial_occupancy',warnings=messages,actual_composition=structure.composition.as_dict(),source_conditions=conditions),None
    if structure.composition.element_composition.reduced_composition!=Composition(formula).reduced_composition:
        raise ValueError('Requested formula differs from actual CIF elemental composition (including missing H)')
    decorated_composition=structure.composition.as_dict()
    structure.remove_oxidation_states()
    if len(structure)>1:
        distances=structure.distance_matrix.copy()
        import numpy as np
        np.fill_diagonal(distances,np.inf)
        if float(distances.min())<.6:raise ValueError('Atomic overlap below 0.6 Angstrom')
    analyzer=SpacegroupAnalyzer(structure,symprec=.01,angle_tolerance=5)
    primitive=analyzer.get_primitive_standard_structure(international_monoclinic=False)
    result=dict(status='ordered_level0_only',actual_composition=structure.composition.as_dict(),source_decorated_composition=decorated_composition,source_conditions=conditions,
                input_atoms=len(structure),primitive_atoms=len(primitive),spacegroup_number=analyzer.get_space_group_number(),
                spacegroup_symbol=analyzer.get_space_group_symbol(),volume_A3=structure.volume,
                symprec_A=.01,standardization='spglib primitive standard cell; raw CIF retained; not DFT relaxed',warnings=messages)
    return result,primitive


SCHEMA='''
PRAGMA foreign_keys=ON;
CREATE TABLE target_formula(formula TEXT PRIMARY KEY,category TEXT NOT NULL,request_json TEXT NOT NULL);
CREATE TABLE single_phase(
 id TEXT PRIMARY KEY, formula TEXT NOT NULL, source TEXT NOT NULL, source_id TEXT,
 raw_path TEXT NOT NULL, raw_sha256 TEXT NOT NULL, normalized_path TEXT,
 status TEXT NOT NULL, spacegroup_number INTEGER, near_equivalent_to TEXT REFERENCES single_phase(id),
 metadata_json TEXT NOT NULL, validation_json TEXT NOT NULL);
CREATE TABLE interface(
 id TEXT PRIMARY KEY, component_formulas_json TEXT NOT NULL, structure_path TEXT,
 structure_sha256 TEXT, metadata_json TEXT NOT NULL, status TEXT NOT NULL);
CREATE TABLE composite(
 id TEXT PRIMARY KEY, component_formulas_json TEXT NOT NULL, structure_path TEXT,
 structure_sha256 TEXT, metadata_json TEXT NOT NULL, status TEXT NOT NULL);
CREATE TABLE layered_sei(
 id TEXT PRIMARY KEY, ordered_layers_json TEXT NOT NULL, interface_ids_json TEXT NOT NULL,
 metadata_json TEXT NOT NULL, status TEXT NOT NULL);
CREATE TABLE existing_evidence(
 id TEXT PRIMARY KEY, single_phase_id TEXT REFERENCES single_phase(id), property_family TEXT NOT NULL,
 source_path TEXT NOT NULL, source_sha256 TEXT NOT NULL, value_json TEXT NOT NULL,
 scope TEXT NOT NULL, numeric_ranking_admitted INTEGER NOT NULL CHECK(numeric_ranking_admitted=0));
CREATE TABLE calculation_request(
 id TEXT PRIMARY KEY,single_phase_id TEXT NOT NULL REFERENCES single_phase(id), level INTEGER NOT NULL,
 status TEXT NOT NULL, request_json TEXT NOT NULL);
CREATE TABLE calculation_record(
 id TEXT PRIMARY KEY,single_phase_id TEXT REFERENCES single_phase(id),
 interface_id TEXT REFERENCES interface(id),composite_id TEXT REFERENCES composite(id),layered_id TEXT REFERENCES layered_sei(id),
 calculation_type TEXT NOT NULL,method_json TEXT NOT NULL,model_scope_json TEXT NOT NULL,
 source_audit_path TEXT NOT NULL,source_audit_sha256 TEXT NOT NULL,provenance_json TEXT NOT NULL,
 CHECK((single_phase_id IS NOT NULL)+(interface_id IS NOT NULL)+(composite_id IS NOT NULL)+(layered_id IS NOT NULL)=1));
CREATE TABLE calculation_geometry(
 id TEXT PRIMARY KEY,calculation_id TEXT NOT NULL REFERENCES calculation_record(id),role TEXT NOT NULL,
 raw_structure_sha256 TEXT NOT NULL,structure_json TEXT NOT NULL,UNIQUE(id,calculation_id));
CREATE TABLE property_observation(
 id TEXT PRIMARY KEY,calculation_id TEXT NOT NULL REFERENCES calculation_record(id),geometry_id TEXT NOT NULL,
 quantity TEXT NOT NULL,value_json TEXT NOT NULL,unit TEXT NOT NULL,quality_scope TEXT NOT NULL,
 numerical_controls_json TEXT NOT NULL,multiobjective_ranking_admitted INTEGER NOT NULL CHECK(multiobjective_ranking_admitted=0),
 FOREIGN KEY(geometry_id,calculation_id) REFERENCES calculation_geometry(id,calculation_id));
CREATE TABLE build_metadata(key TEXT PRIMARY KEY,value_json TEXT NOT NULL);
'''


def build():
    OUT.mkdir(parents=True,exist_ok=True)
    manifest=OUT/'acquisition_manifest.json'
    catalog=json.loads(manifest.read_text(encoding='utf-8'))
    db=OUT/'sei_crystal_phases.sqlite';temporary=OUT/'sei_crystal_phases.sqlite.tmp'
    if temporary.exists():temporary.unlink()
    connection=sqlite3.connect(temporary);connection.executescript(SCHEMA)
    for target in targets():
        connection.execute('INSERT INTO target_formula VALUES(?,?,?)',(target['formula'],target['category'],dump(target)))
    entries={}
    for acquisition in catalog['acquisitions']:
        for row in acquisition['files']:entries[('COD',row['source_id'])]=row
    seeds=json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())
    for seed in seeds:
        formula=seed['source_formula'];ident=seed.get('cod_id')
        if ident and ('COD',ident) not in entries:
            path=ROOT/'inputs/cod'/(ident+'.cif')
            if path.exists():entries[('COD',ident)]=dict(source='COD',source_id=ident,formula_requested=formula,path=path.relative_to(ROOT).as_posix(),sha256=sha(path),metadata=dict(project_seed=seed),source_url=seed['source_url'])
    # Both distinct polymorphs and the experimental partial-occupancy model are retained.
    mp_manifest=OUT/'materials_project_acquisition_manifest.json'
    mp_public_manifest=OUT/'materials_project_OPTIMADE_acquisition_manifest.json'
    for mp_input,expected_source in [(mp_manifest,'MaterialsProject'),(mp_public_manifest,'MaterialsProject_OPTIMADE')]:
        if not mp_input.exists():continue
        upstream=json.loads(mp_input.read_text(encoding='utf-8'))
        if upstream['source']!=expected_source or upstream['credential_included'] or not upstream['source_values_are_not_project_DFT_labels']:
            raise ValueError('Invalid upstream MP acquisition scope')
        for acquisition in upstream['acquisitions']:
            for entry in acquisition['files']:
                if entry['source']!=expected_source or not entry['metadata']['CIF_is_derived_export']:raise ValueError('MP source geometry lineage missing')
                raw_document=ROOT/entry['metadata']['raw_document_path']
                if sha(raw_document)!=entry['metadata']['raw_document_sha256']:raise ValueError('MP raw material document differs')
                if entry['metadata'].get('raw_API_response_path'):
                    if sha(ROOT/entry['metadata']['raw_API_response_path'])!=entry['metadata']['raw_API_response_sha256']:raise ValueError('Actual public MP response changed')
                entries[(expected_source,entry['source_id'])]=entry
    extra=[('gamma_Li3PO4','Li3PO4','inputs/cod/polymorphs/9011924.cif'),
           ('beta_Li3N_ideal','Li3N','inputs/reconstructed_beta_Li3N_v1/ideal_full_occupancy.cif'),
           ('beta_Li3N_partial','Li3N','inputs/reconstructed_beta_Li3N_v1/experimental_average_partial_occupancy.cif')]
    for ident,formula,file in extra:
        path=ROOT/file
        if path.exists():entries[('project_polymorph',ident)]=dict(source='project_polymorph',source_id=ident,formula_requested=formula,path=file,sha256=sha(path),metadata=dict(provenance_scope='Existing project polymorph input; consult original provenance; ideal beta is not experimental partial occupancy'))
    matcher=StructureMatcher(ltol=.1,stol=.2,angle_tol=3,primitive_cell=True,scale=False,attempt_supercell=False)
    families={};source_to_id={};requests=[];records=[]
    for (source,ident),entry in sorted(entries.items()):
        raw=ROOT/entry['path']
        if sha(raw)!=entry['sha256']:raise ValueError('Source CIF hash differs')
        material_id=source+':'+ident;formula=entry['formula_requested'];normalized=None;near=None
        try:validation,structure=normalize(raw,formula)
        except Exception as exc:validation=dict(status='quarantined_parse_or_composition',error=str(exc));structure=None
        if structure is not None:
            from crystal_anion_contract import screen_oxalate_motif
            motif=screen_oxalate_motif(structure)
            if motif['applicable']:
                validation['anion_motif_screen']=motif
                if not motif['geometric_motif_passed']:
                    validation.update(status='quarantined_anion_motif_mismatch',geometric_parse_passed=True)
                    structure=None
        if structure is not None:
            normalized=OUT/'standardized'/(source+'_'+ident+'.cif');normalized.parent.mkdir(exist_ok=True)
            structure.to(filename=str(normalized),fmt='cif')
            # Similarity is advisory, never deletion, and measurement conditions remain in metadata.
            key=(Composition(formula).reduced_formula,validation['spacegroup_number'])
            for previous_id,previous in families.get(key,[]):
                if matcher.fit(structure,previous):near=previous_id;break
            families.setdefault(key,[]).append((material_id,structure))
        connection.execute('INSERT INTO single_phase VALUES(?,?,?,?,?,?,?,?,?,?,?,?)',
            (material_id,formula,source,ident,entry['path'],entry['sha256'],normalized.relative_to(ROOT).as_posix() if normalized else None,
             validation['status'],validation.get('spacegroup_number'),near,dump(entry),dump(validation)))
        source_to_id[(source,ident)]=material_id
        record=dict(id=material_id,formula=formula,**validation,near_equivalent_to=near)
        records.append(record)
        if structure is not None:
            reasons=['review_source_temperature_pressure_and_phase_identity','confirm_PAW_availability_valence_and_spin_SOC_branch','converge_cutoff_and_kmesh_before_property_admission']
            if len(structure)>80:reasons.append('capacity_review_more_than_80_primitive_atoms')
            if near:reasons.append('near_equivalent_source_preserved_review_before_redundant_DFT')
            if source=='MaterialsProject_OPTIMADE':reasons.append('review_upstream_calculated_geometry_functional_and_unexposed_deprecation_status')
            request=dict(material_id=material_id,formula=formula,input_structure=normalized.relative_to(ROOT).as_posix(),
                         source_conditions=validation.get('source_conditions'),
                         input_sha256=sha(normalized),level=1,steps=['cutoff_k_convergence','variable_cell_relaxation','strict_parent_QA','static_electronic'],
                         GPU_required=True,CPU_scientific_fallback=False,auto_submit=False,prelaunch_gates=reasons,
                         reference_protocol='config/transport_elastic_method_contract_v1.json',
                         formation_energy_requires='same_method_elemental_references',hull_requires='same_method_competing_phase_coverage',
                         Level2='only_after_parent_and_method_gates',Level3='defect_or_lithiated_interface_scope_review_required')
            connection.execute('INSERT INTO calculation_request VALUES(?,?,?,?,?)',(material_id+':L1',material_id,1,'prepared_requires_method_review',dump(request)))
            requests.append(request)
    submitted_cases=0
    submission_paths=[OUT/'level1_GPU_cohort_v1_submission.json',OUT/'oxalate_level1_GPU_v1_submission.json']
    submission_paths.extend(ROOT/'results'/f'crystal_cohort_GPU_wave{wave}_submission_v1.json' for wave in (2,3,4,5))
    for submission_path in submission_paths:
        if not submission_path.exists():continue
        submission=json.loads(submission_path.read_bytes())
        package_path=submission.get('package') or 'deployment/'+submission['case']
        array_job=submission.get('Slurm_array_job') or submission['job']
        frozen_package=ROOT/package_path
        if sha(frozen_package/'manifest.json')!=submission['package_manifest_sha256']:raise ValueError('Submitted cohort changed')
        frozen_manifest=json.loads((frozen_package/'manifest.json').read_text())
        for filename,digest in frozen_manifest['files'].items():
            if sha(frozen_package/filename)!=digest:raise ValueError('Submitted cohort input/helper changed')
        for index,material in enumerate(frozen_manifest['materials']):
            request=next(r for r in requests if r['material_id']==material['material_id'])
            if 'submission' in request:raise ValueError('Duplicate Level1 array submission for '+material['material_id'])
            request['submission']=dict(Slurm_array_job=array_job,array_index=index,
                                       runtime_state_requires_refresh=True,package=package_path,
                                       package_manifest_sha256=submission['package_manifest_sha256'],
                                       POSCAR=material['POSCAR'],submitted_case=material['case'])
            connection.execute('UPDATE calculation_request SET status=?,request_json=? WHERE single_phase_id=?',
                               ('submitted_GPU_Slurm_runtime_requires_refresh',dump(request),material['material_id']))
            submitted_cases+=1
    matrix=ROOT/'results/phase_property_matrix.json'
    for row in json.loads(matrix.read_text())['materials']:
        seed=next((s for s in seeds if s['phase']==row['phase']),None)
        phase_id=source_to_id.get(('COD',seed.get('cod_id'))) if seed else None
        connection.execute('INSERT INTO existing_evidence VALUES(?,?,?,?,?,?,?,?)',
            ('legacy:'+row['phase'],phase_id,'scoped_project_evidence_bundle',matrix.relative_to(ROOT).as_posix(),sha(matrix),dump(row),
             'Index only: individual values retain their original cell/method/defect/QA scope; no property is reassigned to the standardized experimental CIF',0))
    geometry=ROOT/'campaigns/periodic_multiphase_geometry_v1'
    registry=json.loads((ROOT/'config/job_registry.json').read_text())
    static_path=registry.get('nitride_static_followup_raw_audit')
    if static_path:
        raw_static=ROOT/static_path
        for row in json.loads(raw_static.read_text())['reports']:
            if not row['all_expected_static_calls_raw_verified']:raise ValueError('Unverified charged static evidence')
            if row['case']=='beta_Li3N_charged_capacity_v1':
                phase_id=source_to_id.get(('project_polymorph','beta_Li3N_ideal'));family='charged_ideal_beta_capacity_SCF_only'
            elif row['case']=='Li3N_refined_endpoint_direction_probe_v1':
                seed=next(s for s in seeds if s['phase']=='Li3N')
                phase_id=source_to_id.get(('COD',seed.get('cod_id')));family='charged_axial_vacancy_negative_direction_probe'
            else:raise ValueError('Unexpected static follow-up case')
            if phase_id is None:raise ValueError('Missing explicit phase-family source binding')
            connection.execute('INSERT INTO existing_evidence VALUES(?,?,?,?,?,?,?,?)',
                ('scoped_static:'+row['case'],phase_id,family,static_path,sha(raw_static),dump(row),
                 'Index of31atom/q-1 actual static calls at their frozen geometries. Not neutral bulk properties, relaxed minima, a complete Hessian, activation energies or conductivity; no source-CIF property reassignment',0))
    for metadata in sorted(geometry.glob('*/*/metadata.json')):
        row=json.loads(metadata.read_text());structure=metadata.parent/'structure.json'
        connection.execute('INSERT INTO composite VALUES(?,?,?,?,?,?)',
            ('project:'+str(metadata.parent.relative_to(geometry)).replace('\\','/'),dump(row['phases']),structure.relative_to(ROOT).as_posix(),sha(structure),dump(row),'geometry_only_no_DFT_composite_properties_admitted'))
    interfaces=ROOT/'campaigns/paper_Ag2S_interface_geometry_v3'
    im=interfaces/'manifest.json'
    def visit(obj):
        if isinstance(obj,dict):
            if 'file' in obj and str(obj['file']).endswith('.json') and 'structure_sha256' in obj:
                path=interfaces/Path(obj['file'].replace('\\','/'))
                if path.exists():
                    if sha(path)!=obj['structure_sha256']:raise ValueError('Interface geometry hash differs')
                    pair=Path(obj['file'].replace('\\','/')).parts[0]
                    connection.execute('INSERT OR IGNORE INTO interface VALUES(?,?,?,?,?,?)',
                        ('project:'+obj['file'].replace('\\','/'),dump(pair.split('_')),path.relative_to(ROOT).as_posix(),sha(path),dump(obj),'geometry_candidate_requires_original_geometry_gate_review'))
            for item in obj.values():visit(item)
        elif isinstance(obj,list):
            for item in obj:visit(item)
    if im.exists():visit(json.loads(im.read_text()))
    pairs=[('LiF','Li2S'),('LiF','AgF'),('Li2S','Ag2S'),('LiF','Li2O'),('LiF','Li3N'),('Li2S','Li3N')]
    for index,pair in enumerate(pairs):
        plan=dict(components=list(pair),priority=0 if index<3 else 1,target_volume_fraction_grid=[i/10 for i in range(1,10)],
                  topology_requests=['periodic_bilayer','nanocrystalline_mosaic'],actual_volume_fractions=None,
                  gates=['admitted_single_phase_parents','surface_polarity_and_stoichiometry','coherent_strain_and_capacity','independent_DFT_interface_validation'],
                  effective_medium_values=None,independent_composite_DFT_properties=None)
        connection.execute('INSERT INTO composite VALUES(?,?,?,?,?,?)',('design:'+'_'.join(pair),dump(pair),None,None,dump(plan),'design_request_no_atomic_structure'))
        connection.execute('INSERT INTO interface VALUES(?,?,?,?,?,?)',('design:'+'_'.join(pair),dump(pair),None,None,dump(plan),'design_request_no_atomic_structure'))
    # A design request with no structure/property label; layer order explicitly includes contacts.
    layer=dict(layers=[dict(position='Li_metal_side',material=None,thickness_nm=None),dict(position='support',material=None,thickness_nm=None),dict(position='electrolyte_side',material=None,thickness_nm=None)],
               status='design_request_no_atomic_structure',missing=['candidate_selection','thicknesses','both_interface_structures','continuous_Li_transport','electronic_leakage','mechanics'],effective_conductivity_S_cm=None)
    connection.execute('INSERT INTO layered_sei VALUES(?,?,?,?,?)',('design:three_functional_layers',dump(layer['layers']),dump([]),dump(layer),layer['status']))
    from crystal_property_ingest import ingest_verified_elastic
    typed_imports=ingest_verified_elastic(connection,ROOT,seeds,source_to_id)
    from crystal_gamma_finite_strain_ingest import ingest_gamma_finite_strain
    typed_imports.extend(ingest_gamma_finite_strain(connection,ROOT))
    from crystal_carbonate_strict_ingest import ingest_carbonate_strict
    typed_imports.extend(ingest_carbonate_strict(connection,ROOT))
    from crystal_beta_Li3N_ingest import ingest_beta_nitride
    typed_imports.extend(ingest_beta_nitride(connection,ROOT))
    from crystal_Ag_reference_ingest import ingest_ag_reference
    typed_imports.extend(ingest_ag_reference(connection,ROOT))
    from analyze_AgF_shear_dual_observable import ingest_agf_shear
    typed_imports.extend(ingest_agf_shear(connection,ROOT))
    from crystal_electronic_ingest import ingest_parent_electronic
    typed_imports.extend(ingest_parent_electronic(connection,ROOT))
    from crystal_AgF_HSE_ingest import ingest_AgF_HSE_sampled_edges
    typed_imports.extend(ingest_AgF_HSE_sampled_edges(connection,ROOT))
    from crystal_cleavage_ingest import ingest_rigid_cleavage
    typed_imports.extend(ingest_rigid_cleavage(connection,ROOT))
    from crystal_adhesion_ingest import ingest_matched_adhesion
    typed_imports.extend(ingest_matched_adhesion(connection,ROOT))
    from crystal_migration_ingest import ingest_closed_migration
    typed_imports.extend(ingest_closed_migration(connection,ROOT,seeds,source_to_id))
    from crystal_alpha_Li3N_basal_ingest import ingest_alpha_Li3N_basal
    typed_imports.extend(ingest_alpha_Li3N_basal(connection,ROOT))
    from crystal_contact_ingest import ingest_contact_witnesses
    typed_imports.extend(ingest_contact_witnesses(connection,ROOT,seeds,source_to_id))
    from crystal_level1_ingest import ingest_closed_level1,index_submitted_native_requests,index_submitted_level1_recoveries,index_submitted_sulfate_recovery
    typed_imports.extend(ingest_closed_level1(connection,ROOT,requests))
    native_requests=index_submitted_native_requests(connection,ROOT)
    recovery_requests=index_submitted_level1_recoveries(connection,ROOT,requests)
    recovery_requests.extend(index_submitted_sulfate_recovery(connection,ROOT,requests))
    from crystal_level1_native_ingest import ingest_closed_level1_native
    native_imports=ingest_closed_level1_native(connection,ROOT)
    typed_imports.extend(native_imports)
    meta=dict(created_utc=datetime.now(timezone.utc).isoformat(),acquisition_manifest_sha256=sha(manifest),
              schema_version=2,inverse_generation_in_scope=False,organic_workflow_separate=True,
              alloy_families=catalog['alloy_families'],organic_separate_classes=catalog['organic_separate_classes'],
              source_values_are_not_project_DFT_labels=True,near_equivalence_is_advisory_no_record_deleted=True,
              script_sha256=sha(Path(__file__)),normalization_and_dedup_parameters=dict(symprec_A=.01,ltol=.1,stol=.2,angle_tol_deg=3,scale=False))
    meta['property_ingester_sha256']=sha(Path(__file__).parent/'crystal_property_ingest.py')
    meta['electronic_ingester_sha256']=sha(Path(__file__).parent/'crystal_electronic_ingest.py')
    meta['migration_ingester_sha256']=sha(Path(__file__).parent/'crystal_migration_ingest.py')
    meta['contact_witness_ingester_sha256']=sha(Path(__file__).parent/'crystal_contact_ingest.py')
    meta['upstream_MP_acquisition_manifest_sha256']=sha(mp_manifest) if mp_manifest.exists() else None
    meta['upstream_MP_OPTIMADE_acquisition_manifest_sha256']=sha(mp_public_manifest) if mp_public_manifest.exists() else None
    meta['anion_motif_contract_sha256']=sha(Path(__file__).parent/'crystal_anion_contract.py')
    missing_source=ROOT/'references/crystal_database_sources/Li2SO3_coordinate_gap_assessment_20261107.json'
    if missing_source.exists():
        missing_assessment=json.loads(missing_source.read_text())
        if missing_assessment['formula']!='Li2SO3' or not missing_assessment['no_global_absence_claim']:raise ValueError('Unexpected coordinate-gap evidence scope')
        meta['Li2SO3_coordinate_gap_evidence']=dict(path=missing_source.relative_to(ROOT).as_posix(),sha256=sha(missing_source),new_verified_coordinates=missing_assessment['new_verified_crystal_coordinates_acquired'],absence_of_all_possible_structures_not_claimed=True)
    supplements=ROOT/'references/crystal_database_sources/Li2SO3_official_supplements_assessment_20261107.json'
    if supplements.exists():
        reviewed=json.loads(supplements.read_text(encoding='utf-8'))
        if reviewed['formula']!='Li2SO3' or not reviewed['no_global_absence_claim'] or reviewed['new_project_DFT_labels']!=0:raise ValueError('Unexpected supplementary-source evidence scope')
        meta['Li2SO3_official_supplements_evidence']=dict(path=supplements.relative_to(ROOT).as_posix(),sha256=sha(supplements),official_supplements_reviewed=len(reviewed['papers']),new_verified_coordinates=reviewed['new_verified_crystal_coordinates_acquired'],project_DFT_labels_added=0)
    for k,v in meta.items():connection.execute('INSERT INTO build_metadata VALUES(?,?)',(k,dump(v)))
    connection.commit()
    if connection.execute('PRAGMA foreign_key_check').fetchall():raise ValueError('Database foreign key violation')
    counts={table:connection.execute('SELECT count(*) FROM '+table).fetchone()[0] for table in ['target_formula','single_phase','interface','composite','layered_sei','existing_evidence','calculation_request','calculation_record','calculation_geometry','property_observation']}
    status=dict(Counter(row['status'] for row in records));connection.close();temporary.replace(db)
    (OUT/'level1_requests.json').write_text(dump(dict(requests=requests,auto_submission=False)),encoding='utf-8')
    (OUT/'phase_catalog.json').write_text(dump(dict(metadata=meta,records=records)),encoding='utf-8')
    report=dict(**meta,counts=counts,phase_status_counts=status,database_sha256=sha(db),database_bytes=db.stat().st_size,
                typed_property_imports=typed_imports,
                Level1_GPU_submitted_cases=submitted_cases,Level1_input_requests_not_submitted=len(requests)-submitted_cases,
                Level2_native_elastic_submitted_cases=len(native_requests),
                Level2_native_elastic_raw_audited_cases=len(native_imports),
                Level1_recovery_submitted_cases=len(recovery_requests),
                atomic_structures=dict(single_phase_ordered=status.get('ordered_level0_only',0),interface_geometry_candidates=counts['interface']-len(pairs),composite_geometry_candidates=counts['composite']-len(pairs),layered=0),
                design_requests=dict(interface=len(pairs),composite=len(pairs),layered=1),
                formula_coverage=sorted({row['formula'] for row in records if row['status']=='ordered_level0_only'}),
                acquired_formulas_with_errors=[row['formula'] for row in catalog['acquisitions'] if row.get('error')],
                normalized_CIF_is_not_DFT_admission=True,full_phase_coverage_claimed=False)
    (OUT/'build_report.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
    (OUT/'executed_database_builder.py').write_bytes(Path(__file__).read_bytes())
    (OUT/'executed_property_ingester.py').write_bytes((Path(__file__).parent/'crystal_property_ingest.py').read_bytes())
    (OUT/'executed_electronic_ingester.py').write_bytes((Path(__file__).parent/'crystal_electronic_ingest.py').read_bytes())
    (OUT/'executed_AgF_HSE_ingester.py').write_bytes((Path(__file__).parent/'crystal_AgF_HSE_ingest.py').read_bytes())
    (OUT/'executed_cleavage_ingester.py').write_bytes((Path(__file__).parent/'crystal_cleavage_ingest.py').read_bytes())
    (OUT/'executed_adhesion_ingester.py').write_bytes((Path(__file__).parent/'crystal_adhesion_ingest.py').read_bytes())
    (OUT/'executed_migration_ingester.py').write_bytes((Path(__file__).parent/'crystal_migration_ingest.py').read_bytes())
    (OUT/'executed_level1_ingester.py').write_bytes((Path(__file__).parent/'crystal_level1_ingest.py').read_bytes())
    print(json.dumps(report,ensure_ascii=True))


if __name__=='__main__':build()
