"""Typed, path-specific charged-vacancy observations from closed raw NEBs.

Experimental phase IDs are lineage only. Every image retains its actual XML
geometry, with the XML artifact hash as raw_structure_sha256. No barrier is
assigned to the neutral bulk elastic cell or to a different polymorph.
"""
from pathlib import Path
import io,json,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from ase.mep import NEB
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.vasp import Incar
from crystal_property_ingest import sha,encode
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import paw_signature,require_same_paw,require_normal_gpu_termination


def checked_barriers(energies):
    values=np.asarray(energies,float)
    if values.ndim!=1 or len(values)<3 or not np.isfinite(values).all():raise ValueError('Invalid path energies')
    # Preserve endpoint maxima; do not manufacture an interior saddle.
    return float(values.max()-values[0]),float(values.max()-values[-1])


def require_complete_controls(controls):
    if not controls['all_expected_calls_closed'] or not controls['frozen_geometry_energy_sensitivity_accepted']:
        raise ValueError('Only complete accepted frozen controls may use the admitted control key')


def carbonate_source(root, audit, package):
    job = audit['source_job']
    if job==195884:
        from audit_phosphate_NEB_terminal_v3 import audit as verify_carbonate
        submission_file='phosphate_class0_NEB_cold_start_v3_submission.json'
        evidence='phosphate_NEB_terminal_raw_evidence'
        campaign='charged_NEB_phosphate_cold_start_v3'
    else:
        from audit_carbonate_NEB_terminal_v1 import audit as verify_carbonate
        submission_file=f'carbonate_NEB_terminal_archive_submission_{job}.json'
        evidence='carbonate_NEB_terminal_raw_evidence'
        campaign='charged_NEB_v2'
    submission = json.loads((root/'results'/submission_file).read_bytes())
    folder = root/f"results/{evidence}/job{job}_archive{submission['archive_job']}"
    receipt_path = folder/'collection_receipt.json'
    receipt = json.loads(receipt_path.read_bytes())
    checked=verify_carbonate(job, receipt_path)
    if ({k:v for k,v in checked.items() if k!='analyzer_sha256'}!={k:v for k,v in audit.items() if k!='analyzer_sha256'}
        or not audit['full_path_raw_accepted']):
        raise ValueError('Carbonate terminal audit cannot be reconstructed')
    manifest = (package/'manifest.json').read_bytes()
    prefix = f"campaigns/{campaign}/{json.loads(manifest)['case']}/job_{job}/"
    archive = root/receipt['local_file']
    with zipfile.ZipFile(archive) as raw:
        result = json.loads(raw.read(prefix+'result.json'))
    checks = [
        dict(row, raw_call_sha256=row['raw_archive_sha256'], raw_call=prefix+f"image{row['image']:02d}/call_{row['call']:05d}.zip")
        for row in audit['raw_quantum_checks'] if 'image' in row
    ]
    normalized = dict(audit, job=str(job), metadata=result['metadata'], full_pilot_force_gate_accepted=True,
                      package_manifest_sha256=sha(manifest), source_checkpoint=receipt,
                      source_climb_trajectory_sha256=audit['climb_trajectory_sha256'], raw_checks=checks,
                      energies_eV=result['energies_eV'], CI_force_target_eV_A=.04,
                      reconstructed_CI_fmax_eV_A=audit['CI_fmax_eV_A'])
    return normalized, archive, prefix


def ingest_closed_migration(connection,root,seeds,source_to_id):
    registry=json.loads((root/'config/job_registry.json').read_text(encoding='utf-8'));imported=[];audits=[]
    cases=[
        ('Li2O_charged_NEB_raw_audit','Li2O_charged_NEB_P40_v1','Li2O_frozen_cut_k_raw_audit','Li2O_frozen_checks_v1'),
        ('Li3N_direct_vertical_NEB_raw_audit','Li3N_direct_vertical_NEB_P40_v1','Li3N_direct_vertical_frozen_raw_audit','Li3N_direct_vertical_frozen_checks_v1')]
    if registry.get('Li2O_strict_parent_NEB_raw_audit'):
        cases.append(('Li2O_strict_parent_NEB_raw_audit','Li2O_strict_parent_NEB_P40_v1',
                      'Li2O_strict_parent_frozen_raw_audit','Li2O_strict_parent_frozen_checks_v2'))
    if registry.get('Li2S_size_NEB_complete_raw_audit'):
        cases.append(('Li2S_size_NEB_complete_raw_audit','Li2S_size_NEB_V100_v1',
                      'Li2S_size_frozen_complete_raw_audit','Li2S_size_frozen_checks_v1'))
    if registry.get('LiF_tight_seeded_NEB_complete_raw_audit'):
        cases.append(('LiF_tight_seeded_NEB_complete_raw_audit','LiF_tight_seeded_NEB_P40_v1',
                      'LiF_tight_path_frozen_complete_raw_audit','LiF_tight_path_frozen_checks_v1'))
    carbonate_key = 'carbonate_class2_NEB_actual_raw_audit'
    if registry.get(carbonate_key):
        cases.append((carbonate_key,'carbonate_class2_NEB_GPU_v1',
                      'carbonate_class2_frozen_checks_actual_raw_audit','carbonate_class2_frozen_checks_GPU_v1'))
    for index in (0,1):
        key=f'carbonate_class{index}_NEB_actual_raw_audit'
        if registry.get(key):
            cases.append((key,f'carbonate_class{index}_NEB_GPU_v1',f'carbonate_class{index}_frozen_checks_actual_raw_audit',f'carbonate_class{index}_frozen_checks_GPU_v1'))
    phosphate_key='phosphate_class0_NEB_actual_raw_audit'
    if registry.get(phosphate_key):
        cases.append((phosphate_key,'phosphate_class0_NEB_GPU_v1','phosphate_class0_frozen_checks_actual_raw_audit','phosphate_class0_frozen_checks_GPU_v1'))
    for key,package_name,control_key,control_package_name in cases:
        audit_file=registry[key];audit_path=root/audit_file;a=json.loads(audit_path.read_text())
        package=root/'deployment'/package_name
        carbonate=key==phosphate_key or (key.startswith('carbonate_class') and key.endswith('_NEB_actual_raw_audit'))
        if carbonate:
            a,archive,prefix=carbonate_source(root,a,package)
        job=a['job']
        if key=='LiF_tight_seeded_NEB_complete_raw_audit':
            from audit_LiF_tight_seeded_NEB_v1 import audit as verify_tight_LiF
            matches=list((root/'results/dedicated_checkpoints').glob('*/'+a['source_checkpoint']['local_file']))
            if len(matches)!=1:raise ValueError('Unique tight LiF raw checkpoint required')
            checked=verify_tight_LiF(matches[0].parent/'manifest.json')
            if {k:v for k,v in checked.items() if k!='checked_utc'}!={k:v for k,v in a.items() if k!='checked_utc'} or not checked['full_tight_path_raw_accepted']:raise ValueError('Actual tight LiF raw audit cannot be reconstructed')
            a=dict(a,metadata=json.loads((root/'deployment'/package_name/'manifest.json').read_bytes())['metadata'],full_pilot_force_gate_accepted=True)
        meta=a['metadata']
        if not a['full_pilot_force_gate_accepted']:raise ValueError('Unaccepted source NEB')
        manifest=json.loads((package/'manifest.json').read_text())
        if sha((package/'manifest.json').read_bytes())!=a['package_manifest_sha256'] or (not carbonate and manifest['metadata']!=meta):raise ValueError('NEB package identity differs')
        parent_binding=None
        if key=='Li2O_strict_parent_NEB_raw_audit':
            from audit_strict_Li2O_source_binding import audit as verify_parent_binding
            parent_binding=verify_parent_binding(root)
            if parent_binding['package_manifest_sha256']!=a['package_manifest_sha256']:
                raise ValueError('Strict neutral-parent binding belongs to another path')
        for name,digest in manifest['files'].items():
            if sha((package/name).read_bytes())!=digest:raise ValueError('NEB package member differs')
        if not carbonate:
            paths=list((root/'results/dedicated_checkpoints').glob('*/'+a['source_checkpoint']['local_file']))
            if len(paths)!=1 or sha(paths[0].read_bytes())!=a['source_checkpoint']['sha256']:raise ValueError('NEB raw archive identity differs')
            archive=paths[0]
            prefix='campaigns/dedicated_charged_NEB_v1/'+job+'/'
        endpoint_paw=paw_signature((package/'initial/vasprun.xml').read_bytes());require_same_paw((package/'final/vasprun.xml').read_bytes(),endpoint_paw)
        frames=[];frame_sources=[]
        with zipfile.ZipFile(archive) as outer,tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);trajectory=outer.read(prefix+'climb.traj')
            if sha(trajectory)!=a['source_climb_trajectory_sha256']:raise ValueError('NEB trajectory identity differs')
            (folder/'climb.traj').write_bytes(trajectory);images=read(folder/'climb.traj',index='-7:')
            if len(images)!=(7 if carbonate else manifest['intermediate_images']+2):raise ValueError('Wrong NEB frame count')
            for index,image in enumerate(images):
                leaf=folder/str(index);leaf.mkdir();raw_evidence={}
                if index in [0,len(images)-1]:
                    endpoint='initial' if index==0 else 'final'
                    (leaf/'vasprun.xml').write_bytes((package/endpoint/'vasprun.xml').read_bytes())
                    raw_evidence=dict(package=package_name,endpoint=endpoint,package_manifest_sha256=a['package_manifest_sha256'])
                else:
                    evidence=next(row for row in a['raw_checks'] if row['image']==index)
                    raw=outer.read(evidence['raw_call'])
                    if sha(raw)!=evidence['raw_call_sha256']:raise ValueError('NEB force-call archive differs')
                    with zipfile.ZipFile(io.BytesIO(raw)) as nested:
                        for name in ['INCAR','KPOINTS','vasprun.xml']:(leaf/name).write_bytes(nested.read(name))
                        require_normal_gpu_termination(nested.read('OUTCAR'),nested.read('vasp.stdout'))
                    if sha((leaf/'vasprun.xml').read_bytes())!=evidence['XML_sha256']:raise ValueError('NEB force-call XML differs')
                    raw_evidence=dict(raw_call=evidence['raw_call'],raw_call_sha256=evidence['raw_call_sha256'])
                xml=(leaf/'vasprun.xml').read_bytes();require_same_paw(xml,endpoint_paw)
                q=charge_and_result(leaf);actual=read(leaf/'vasprun.xml',format='vasp-xml')
                if q['charge_e']!=meta['charge_e'] or q['NELECT']!=meta['NELECT'] or len(actual)!=meta['atoms']:raise ValueError('NEB quantum state differs')
                _,distance=find_mic(actual.positions-image.positions,actual.cell,pbc=True)
                if actual.get_chemical_symbols()!=image.get_chemical_symbols() or not np.allclose(actual.cell.array,image.cell.array,atol=1e-7,rtol=0) or max(distance)>1e-6:raise ValueError('NEB image geometry differs')
                if abs(q['energy_eV']-image.get_potential_energy())>1e-7 or not np.allclose(q['forces_eV_A'],image.get_forces(),atol=1e-7,rtol=0):raise ValueError('NEB actual energy/force differs')
                tree=ET.fromstring(xml)
                incar=dict(Incar.from_str('\n'.join(node.attrib['name']+' = '+node.text.strip() for node in tree.find('incar') if node.text)))
                generation=tree.find('kpoints/generation');mesh=[int(x) for x in generation.find("v[@name='divisions']").text.split()]
                shift=[float(x) for x in generation.find("v[@name='usershift']").text.split()]
                if incar['ENCUT']!=meta['ENCUT_eV'] or mesh!=meta['kmesh'] or generation.attrib['param']!='Gamma' or any(shift):raise ValueError('NEB actual cut/k differs')
                if incar['ISPIN']!=1 or incar.get('LHFCALC',False) or incar.get('LSORBIT',False) or str(incar['GGA']).upper()!='PE':raise ValueError('NEB electronic method differs')
                frames.append((AseAtomsAdaptor.get_structure(actual).as_dict(),sha(xml)))
                frame_sources.append(dict(index=index,XML_sha256=sha(xml),INCAR=incar,energy_eV=q['energy_eV'],**raw_evidence))
            energies=np.array([image.get_potential_energy() for image in images]);forward,reverse=checked_barriers(energies)
            forces=NEB(images,climb=True,method='improvedtangent',parallel=False).get_forces();fmax=float(np.linalg.norm(forces,axis=1).max())
            if not np.isfinite(fmax) or fmax>a['CI_force_target_eV_A'] or abs(fmax-a['reconstructed_CI_fmax_eV_A'])>1e-7:raise ValueError('NEB chain force gate differs')
            if abs(forward-a['forward_barrier_eV'])>1e-7 or abs(reverse-a['reverse_barrier_eV'])>1e-7 or not np.allclose(energies,a['energies_eV'],atol=1e-7,rtol=0):raise ValueError('NEB barrier reconstruction differs')
        control_file=registry.get(control_key) if control_key else None;controls=json.loads((root/control_file).read_text()) if control_file else None
        control_package=root/'deployment'/control_package_name if control_package_name else None
        control_manifest_path=control_package/'manifest.json' if control_package else None
        control_manifest=json.loads(control_manifest_path.read_text()) if controls else None
        control_identity=None
        if controls:
            require_complete_controls(controls)
            if carbonate:
                from audit_carbonate_class2_frozen_checks_v1 import audit_archive,source_preflight
                if key==phosphate_key:
                    from audit_phosphate_frozen_controls_20261117 import source_preflight as phosphate_preflight
                    frozen,config,source=phosphate_preflight()
                else:
                    class_index=next(i for i in (0,1,2) if package_name==f'carbonate_class{i}_NEB_GPU_v1')
                    frozen,config,source=source_preflight(class_index)
                checkpoint=controls['source_checkpoint']
                checked=audit_archive(root/checkpoint['local_file'],checkpoint,frozen,config,source)
                if key==phosphate_key:
                    shared=(root/control_file).parent/'shared_raw_validator.py'
                    if sha(shared.read_bytes())!=controls['shared_raw_validator_sha256']:raise ValueError('Phosphate shared raw validator snapshot changed')
                    checked['shared_raw_validator_sha256']=sha((root/'scripts/audit_carbonate_class2_frozen_checks_v1.py').read_bytes())
                executed=(root/control_file).parent/'executed_analyzer.py'
                if sha(executed.read_bytes())!=controls['analyzer_sha256']:
                    raise ValueError('Retained carbonate control auditor changed')
                if ({k:v for k,v in checked.items() if k!='analyzer_sha256'}!={k:v for k,v in controls.items() if k!='analyzer_sha256'}
                    or checked['source_trajectory_sha256']!=sha(trajectory)):
                    raise ValueError('Actual carbonate frozen controls cannot be reconstructed')
                control_source_sha=controls['source_package_manifest_sha256']
                control_identity=dict(kind='phosphate_six_call_actual_raw_reaudit' if key==phosphate_key else 'carbonate_six_call_actual_raw_reaudit',audit=control_file,
                                      audit_sha256=sha((root/control_file).read_bytes()),source_job=source['job'])
            elif key=='LiF_tight_seeded_NEB_complete_raw_audit':
                from audit_LiF_tight_path_frozen_checks_v1 import audit as audit_tight_controls
                if controls.get('case')!='LiF_tight_path_frozen_checks_v1' or len(controls.get('source_jobs',[]))!=1:raise ValueError('Exact six-call tight LiF control source required')
                source=controls['source_jobs'][0]
                matches=list((root/'results/dedicated_checkpoints').glob('*/'+source['checkpoint']['local_file']))
                if len(matches)!=1 or sha(matches[0].read_bytes())!=source['checkpoint']['sha256']:raise ValueError('Unique actual tight LiF control checkpoint required')
                checked=audit_tight_controls(matches[0].parent/'manifest.json')
                if checked!=controls:raise ValueError('Actual tight LiF six-call raw audit cannot be reconstructed')
                control_source_sha=controls['source_package_manifest_sha256']
                control_identity=dict(kind='tight_LiF_six_call_actual_raw_reaudit',audit=control_file,audit_sha256=sha((root/control_file).read_bytes()),source_job=source['job'])
            elif controls.get('case')=='Li2S_size_mixed_frozen_v2':
                if key!='Li2S_size_NEB_complete_raw_audit':raise ValueError('Mixed sulfide controls cannot label another path')
                from audit_Li2S_size_mixed_frozen_v2 import audit as audit_mixed_controls
                sources=controls['source_jobs']
                manifests=[]
                for row in sources:
                    matches=list((root/'results/dedicated_checkpoints').glob('*/'+row['checkpoint']['local_file']))
                    if len(matches)!=1 or sha(matches[0].read_bytes())!=row['checkpoint']['sha256']:raise ValueError('Unique mixed-source checkpoint archive required')
                    manifests.append(matches[0].parent/'manifest.json')
                checked=audit_mixed_controls(*manifests)
                if checked!=controls:raise ValueError('Actual mixed-source numerical audit cannot be reconstructed')
                control_source_sha=controls['original_package_manifest_sha256']
                control_identity=dict(kind='explicit_two_job_six_call_raw_reaudit',audit=control_file,audit_sha256=sha((root/control_file).read_bytes()),source_jobs=[row['job'] for row in sources])
            else:
                control_source_sha=controls['source_package_manifest_sha256']
            control_meta=control_manifest if carbonate else control_manifest['metadata']
            if sha(control_manifest_path.read_bytes())!=control_source_sha or control_meta['source_trajectory_sha256']!=sha(trajectory):
                raise ValueError('Frozen numerical control belongs to another path')
            for record in control_manifest['records']:
                control_image=read(control_package/record['folder']/'POSCAR',format='vasp');reference=images[record['image_index']]
                _,distance=find_mic(control_image.positions-reference.positions,reference.cell,pbc=True)
                if control_image.get_chemical_symbols()!=reference.get_chemical_symbols() or not np.allclose(control_image.cell.array,reference.cell.array,atol=1e-7,rtol=0) or max(distance)>1e-6:
                    raise ValueError('Frozen control geometry differs from this path')
            if parent_binding is not None:
                identity_path=root/registry['Li2O_strict_parent_complete_frozen_identity_audit']
                identity=json.loads(identity_path.read_bytes())
                if not identity['all6_actual_XML_PAW_GPU_normal_termination_verified'] or identity['numerical_summary_sha256']!=sha((root/control_file).read_bytes()) or identity['source_package_manifest_sha256']!=controls['source_package_manifest_sha256'] or identity['source_checkpoint']['sha256']!=controls['source_checkpoint_sha256']:
                    raise ValueError('Strict-parent numerical controls lack the matching actual-identity audit')
                control_identity=dict(path=identity_path.relative_to(root).as_posix(),sha256=sha(identity_path.read_bytes()))
        winding_file=registry.get('Li3N_direct_vertical_NEB_winding_audit') if meta['phase']=='Li3N' else None
        winding=json.loads((root/winding_file).read_text()) if winding_file else None
        if winding and (winding['source_trajectory_sha256']!=sha(trajectory) or winding['source_raw_audit_sha256']!=sha(audit_path.read_bytes())):
            raise ValueError('Winding evidence belongs to another path')
        calc='DFT:NEB:'+job;ids=[calc+':image'+str(i).zfill(2) for i in range(len(frames))]
        scope=dict(phase=meta['phase'],charge_e=meta['charge_e'],NELECT=meta['NELECT'],atoms=meta['atoms'],
                   original_model_metadata=meta,experimental_phase_link_scope='source family only, not experimental or neutral-bulk geometry',
                   ordered_image_geometry_ids=ids,raw_structure_hash_representation='actual XML source artifact hash for each image',
                   imposed_periodic_vacancy=True,equilibrium_carrier_density_verified=False,size_convergence=False,
                   complete_migration_network=False,absolute_conductivity_assigned=False,full_phonon_stability_verified=False,
                   stable_alpha_phase_proven=False if meta['phase']=='Li3N' else None,
                   actual_path_winding=winding,actual_path_scope=winding['accepted_actual_path_scope'] if winding else 'specified source vacancy path only')
        method=dict(algorithm='ASE improvedtangent climbing-image NEB',ENCUT_eV=meta['ENCUT_eV'],kmesh=meta['kmesh'],
                    actual_XML_PAW_signature=endpoint_paw,actual_per_image_INCAR=[row['INCAR'] for row in frame_sources],
                    raw_force_evaluation='scalar nonspin PBE; charged periodic model with compensating background')
        provenance=dict(source_archive=a['source_checkpoint'],trajectory_sha256=sha(trajectory),actual_image_sources=frame_sources,
                        source_raw_audit=audit_file,source_raw_audit_sha256=sha(audit_path.read_bytes()),
                        frozen_checks_path=control_file,frozen_checks_sha256=sha((root/control_file).read_bytes()) if control_file else None,
                        frozen_control_package_manifest=control_manifest_path.relative_to(root).as_posix() if control_manifest_path else None,
                        frozen_control_package_manifest_sha256=sha(control_manifest_path.read_bytes()) if control_manifest_path else None,
                        winding_audit_path=winding_file,winding_audit_sha256=sha((root/winding_file).read_bytes()) if winding_file else None,
                        importer_sha256=sha(Path(__file__).read_bytes()),new_DFT_performed=False)
        if controls and key=='LiF_tight_seeded_NEB_complete_raw_audit':
            provenance['tight_LiF_frozen_controls_actual_identity_audit']=control_identity
        if controls and carbonate:
            provenance['carbonate_frozen_controls_actual_identity_audit']=control_identity
        if controls and controls.get('case')=='Li2S_size_mixed_frozen_v2':
            provenance['mixed_frozen_controls_actual_identity_audit']=control_identity
        if parent_binding is not None:
            provenance['strict_neutral_parent_and_endpoint_binding']=parent_binding
            provenance['strict_frozen_controls_actual_identity_audit']=control_identity
        numerical=dict(CI_force_target_eV_A=a['CI_force_target_eV_A'],actual_CI_fmax_eV_A=fmax,
                       frozen_geometry_energy_sensitivity=controls,full_higher_setting_path_reoptimization=False,
                       size_convergence=False,complete_migration_network=False,ionic_conductivity_S_cm=None)
        seed=next(s for s in seeds if s['phase']==meta['phase']);phase_id=source_to_id[('COD',seed['cod_id'])]
        connection.execute('INSERT INTO calculation_record(id,single_phase_id,calculation_type,method_json,model_scope_json,source_audit_path,source_audit_sha256,provenance_json) VALUES(?,?,?,?,?,?,?,?)',
                           (calc,phase_id,'charged_vacancy_CI_NEB',encode(method),encode(scope),audit_file,sha(audit_path.read_bytes()),encode(provenance)))
        for index,(structure,raw_hash) in enumerate(frames):
            role='initial_endpoint' if index==0 else 'final_endpoint' if index==len(frames)-1 else 'intermediate_image_'+str(index)
            connection.execute('INSERT INTO calculation_geometry VALUES(?,?,?,?,?)',(ids[index],calc,role,raw_hash,encode(structure)))
        for quantity,value,anchor in [('forward_path_barrier_eV',forward,ids[0]),('reverse_path_barrier_eV',reverse,ids[-1]),('ordered_image_energies_eV',energies.tolist(),ids[0])]:
            connection.execute('INSERT INTO property_observation VALUES(?,?,?,?,?,?,?,?,?)',(calc+':'+quantity,calc,anchor,quantity,encode(value),'eV','raw_verified_specified_path_only_no_size_network_or_conductivity_admission',encode(numerical),0))
        imported.append(dict(calculation_id=calc,phase=meta['phase'],observations=3,actual_charged_path_images=len(frames),source_audit=audit_file))
        audits.append(dict(calculation_id=calc,forward_barrier_eV=forward,reverse_barrier_eV=reverse,actual_CI_fmax_eV_A=fmax,ordered_image_geometry_ids=ids,provenance=provenance))
    output=root/'results/crystal_database_v1/migration_materialization_audit.json'
    output.write_text(json.dumps(dict(new_DFT_performed=False,audits=audits),indent=2,allow_nan=False),encoding='utf-8')
    return imported
