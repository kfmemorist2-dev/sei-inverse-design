"""Independent raw audit of bounded GPU relaxations and inherited original scans."""
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
import argparse,hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from pymatgen.io.ase import AseAtomsAdaptor
from audit_Li2SO4_closed_stages_v1 import audit as audit_original
from crystal_level1_contract import gamma_mesh,static_difference
from crystal_electronic_ingest import checked_sampled_edges
from sulfate_motif_contract import screen_sulfate_motif
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result
from gamma_mesh_contract import unshifted_gamma_mesh

ROOT=Path(__file__).resolve().parents[1]
CASE='sulfate_Level1_chunked_GPU_v1'
FINALS=['final_static','final_cutoff_control','final_kpoint_control']
def sha(data):return hashlib.sha256(data).hexdigest()

def source_preflight():
    package=ROOT/'deployment'/CASE;payload=(package/'manifest.json').read_bytes();config=json.loads(payload)
    submitted=json.loads((ROOT/'results/sulfate_Level1_chunked_GPU_submission_v1.json').read_bytes())
    if sha(payload)!=submitted['package_manifest_sha256']:raise ValueError('Submitted recovery manifest differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen recovery input/helper differs')
    original_path=ROOT/submitted['source_closed_stages_audit'];original=json.loads(original_path.read_bytes())
    if sha(original_path.read_bytes())!=config['source_closed_stages_audit_sha256'] or (package/'source_closed_stages_audit.json').read_bytes()!=original_path.read_bytes() or sha(original_path.with_suffix('.executed_analyzer.py').read_bytes())!=original['analyzer_sha256']:
        raise ValueError('Original executed source audit differs')
    checked=audit_original((ROOT/original['source_archive_receipt']['source_terminal_scheduler_proof']).parent/'collection_receipt.json')
    for key,value in checked.items():
        if key not in ['checked_utc','analyzer_sha256'] and value!=original[key]:raise ValueError('Original five scans/two normal relaxations/restart evidence cannot be reconstructed: '+key)
    expected={'source_job':195006,'ionic_steps_per_process':8,'maximum_relaxation_processes':32,
              'required_consecutive_parent_gates':2,'force_limit_eV_A':.005,'stress_component_limit_GPa':.05,
              'unchanged_cutoff_eV':950,'selected_kmesh':[8,6,5],'earlier_closed_scan_count':5,'earlier_closed_scans_recomputed':False}
    if any(config[k]!=v for k,v in expected.items()):raise ValueError('Frozen recovery numerical contract differs')
    if sha((package/'restart_seed_POSCAR').read_bytes())!=original['restart_seed_CONTCAR_sha256'] or config['source_last_closed_XML_sha256']!=original['last_closed_XML_sha256']:
        raise ValueError('Previous normal-closure seed binding differs')
    if not original['source_terminal_scheduler_state_independently_verified'] or original['source_snapshot_stage']!='parent_requires_further_relaxation' or original['actual_closed_static_scan_count']!=5 or original['actual_closed_relaxation_count']!=2:raise ValueError('Independent normal-but-unaccepted terminal source required')
    seed_motif=screen_sulfate_motif(AseAtomsAdaptor.get_structure(read(package/'restart_seed_POSCAR',format='vasp')))
    if not seed_motif['geometric_motif_passed']:raise ValueError('Actual closed seed fails prospective source sulfate connectivity')
    return package,config,original,submitted

def geometry_difference(a,b):
    if a.get_chemical_symbols()!=b.get_chemical_symbols() or not np.allclose(a.cell.array,b.cell.array,atol=1e-7,rtol=0):return None
    _,distance=find_mic(a.positions-b.positions,b.cell,pbc=True)
    return float(max(distance))

def audit_leaf(z,prefix,expected_input,expected_incar,mesh,config,job,relax,memory_required=True):
    """Never assign the final XML derivatives to an unevaluated next CONTCAR."""
    with tempfile.TemporaryDirectory() as tmp:
        leaf=Path(tmp)
        for name in ['INCAR','KPOINTS','POSCAR','CONTCAR','vasprun.xml']:(leaf/name).write_bytes(z.read(prefix+name))
        initial_payload=(leaf/'POSCAR').read_bytes()
        if initial_payload!=expected_input.replace(b'\r\n',b'\n'):raise ValueError('Actual restart/static input is not the preceding CONTCAR')
        inc=Incar.from_file(leaf/'INCAR')
        actual_inc={k:v for k,v in dict(inc).items() if k!='SYSTEM'}
        desired={k:v for k,v in dict(expected_incar).items() if k!='SYSTEM'}
        if actual_inc!=desired:raise ValueError('Actual INCAR differs beyond descriptive SYSTEM')
        xml=(leaf/'vasprun.xml').read_bytes();tree=ET.fromstring(xml)
        require_same_paw(xml,config['actual_XML_PAW_signature'])
        require_normal_gpu_termination(z.read(prefix+'OUTCAR'),z.read(prefix+'vasp.stdout'))
        backend=json.loads(z.read(prefix+'GPU_backend.json'))
        if backend['Slurm_job_id']!=str(job) or backend['binary_sha256']!=config['required_GPU_binary_sha256'] or backend['CPU_fallback_allowed'] or not backend['CUDA_VISIBLE_DEVICES']:
            raise ValueError('Actual approved Slurm GPU execution differs')
        def parameter(name):
            item=tree.find("parameters//i[@name='"+name+"']")
            if item is None:raise ValueError('Missing actual XML parameter '+name)
            return item.text.strip()
        for key in ['IBRION','ISIF','NSW','ISPIN','ISYM','ISMEAR','NELM']:
            if int(parameter(key))!=int(inc[key]):raise ValueError('Actual XML branch differs: '+key)
        for key,value in [('ENMAX',inc['ENCUT']),('EDIFF',1e-8),('EDIFFG',-.003),('POTIM',.2),('SIGMA',.05)]:
            if float(parameter(key))!=value:raise ValueError('Actual XML precision differs: '+key)
        if parameter('GGA').upper()!='PE' or unshifted_gamma_mesh((leaf/'KPOINTS').read_text())!=mesh or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=mesh:raise ValueError('Actual scalar PBE/k mesh differs')
        for key in ['LHFCALC','LSORBIT','LNONCOLLINEAR','LDAU']:
            if parameter(key).upper() not in ['F','FALSE','.FALSE.']:raise ValueError('Actual Hamiltonian differs')
        steps=tree.findall('calculation');iterations=[len(step.findall('scstep')) for step in steps]
        if not iterations or any(n<=0 or n>=160 for n in iterations):raise ValueError('Unclosed electronic iteration in recovery')
        if relax and len(steps)>8:raise ValueError('Bounded relaxation process exceeded 8 ionic calculations')
        if not relax and len(steps)!=1:raise ValueError('Static control is not a single evaluated geometry')
        q=charge_and_result(leaf)
        if q['charge_e']!=0 or q['NELECT']!=144 or q['forces_eV_A'].shape!=(28,3):raise ValueError('Actual neutral 28atom/144electron sulfate differs')
        force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=np.asarray(q['stress_VASP_kbar'])*.1
        free=float(steps[-1].find("energy/i[@name='e_fr_energy']").text)
        if not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(stress).all() or not np.isfinite(q['energy_eV']) or abs(free-q['energy_eV'])/28>.0001:raise ValueError('Nonfinite derivatives or inconsistent free/E0 energy semantics')
        initial=read(leaf/'POSCAR',format='vasp');actual=read(leaf/'vasprun.xml',format='vasp-xml');cont=read(leaf/'CONTCAR',format='vasp')
        if Counter(actual.get_chemical_symbols())!={'Li':8,'O':16,'S':4} or any(a.get_chemical_symbols()!=initial.get_chemical_symbols() for a in [actual,cont]):raise ValueError('Recovery species/composition/order changed')
        if any(not np.isfinite(a.positions).all() or np.linalg.det(a.cell.array)<=0 for a in [initial,actual,cont]):raise ValueError('Invalid recovery structure')
        separation=geometry_difference(actual,cont)
        if not relax:
            if separation is None or separation>1e-6 or geometry_difference(actual,initial) is None or geometry_difference(actual,initial)>1e-6:raise ValueError('Static XML/CONTCAR/input geometries differ')
        # In a capped relaxation, CONTCAR can be the next proposed geometry.
        # Preserve both hashes/structures; final independent static gates decide admission.
        evaluated_equals_restart=separation is not None and separation<=1e-6
        if relax and not evaluated_equals_restart and len(steps)!=8:raise ValueError('Unevaluated restart geometry is only allowed at the frozen ionic-step cap')
        memory=[]
        if prefix+'resident_memory_samples.json' in z.namelist():memory=json.loads(z.read(prefix+'resident_memory_samples.json'))
        if memory_required and prefix+'resident_memory_samples.json' not in z.namelist():raise ValueError('Actual bounded-process memory record absent')
        if any(not isinstance(s.get('pid'),int) or s['pid']<=0 or not isinstance(s.get('VmRSS_KiB'),int) or s['VmRSS_KiB']<0 or 'utc' not in s for s in memory):raise ValueError('Invalid actual resident memory sample')
        value=dict(energy_eV=q['energy_eV'],max_force_eV_A=force,stress_GPa=stress.tolist(),ENCUT_eV=inc['ENCUT'],kmesh=mesh)
        proof=dict(XML_sha256=sha(xml),CONTCAR_sha256=sha((leaf/'CONTCAR').read_bytes()),POSCAR_sha256=sha(initial_payload),INCAR_sha256=sha((leaf/'INCAR').read_bytes()),
                   actual_charge_e=0,actual_NELECT=144,normal_GPU_termination_verified=True,all_SCF_steps_verified=True,ionic_calculations=len(steps),
                   actual_max_force_eV_A=force,actual_max_stress_component_GPa=float(abs(stress).max()),actual_GPU_backend=backend,
                   restart_CONTCAR_is_last_evaluated_geometry=evaluated_equals_restart,XML_CONTCAR_MIC_difference_A=separation,
                   maximum_sampled_resident_KiB=max((s['VmRSS_KiB'] for s in memory),default=0),memory_samples=len(memory),
                   derivatives_belong_to='last evaluated XML geometry; never inferred at a different restart CONTCAR')
        return value,proof,actual,(leaf/'CONTCAR').read_bytes(),tree

def audit(source_only=False,receipt_path=None):
    package,config,original,submitted=source_preflight()
    if source_only:
        return dict(source_only=True,original_five_scans_and_two_relaxations_raw_reaudited=True,actual_restart_seed_lineage_verified=True,
                    package_manifest_sha256=sha((package/'manifest.json').read_bytes()),previous_source_job=195006,
                    new_recovery_outputs_verified=0,raw_level1_parent_and_controls_audit_passed=False,
                    memory_improvement_verified=False,elastic_tensor=None,ionic_conductivity_S_cm=None,
                    analyzer_sha256=sha(Path(__file__).read_bytes()),checked_utc=datetime.now(timezone.utc).isoformat())
    if receipt_path is None:raise ValueError('An actual collected terminal recovery receipt is required')
    return audit_terminal(package,config,original,submitted,receipt_path)

def audit_terminal(package,config,original,submitted,receipt_path):
    receipt=json.loads(receipt_path.read_bytes());job=submitted['Slurm_job'];entry=config['source_case']
    archive=ROOT/receipt['local_file'];prefix=f'campaigns/{CASE}/{entry["case"]}/job_{job}/'
    if receipt['case']!=CASE or receipt['source_job']!=job or receipt['source_scheduler_state']!='COMPLETED' or receipt['licensed_payload_included'] or not receipt['transfer_SHA_and_length_verified'] or receipt['package_manifest_sha256']!=sha((package/'manifest.json').read_bytes()):raise ValueError('Actual terminal recovery/transfer identity differs')
    if archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256']:raise ValueError('Recovery archive SHA/length differs')
    checks=[];values={};structures={};edges={};inputs={};outputs={};xml_hashes={}
    with zipfile.ZipFile(archive) as z:
        names=z.namelist()
        if len(names)!=receipt['files'] or len(set(names))!=len(names) or any(Path(n).name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'} or '..' in Path(n).parts or n.startswith('/') for n in names):raise ValueError('Unexpected public recovery members')
        if z.read('deployment/'+CASE+'/manifest.json')!=(package/'manifest.json').read_bytes():raise ValueError('Archived frozen manifest differs')
        for name in config['files']:
            if z.read('deployment/'+CASE+'/'+name)!=(package/name).read_bytes():raise ValueError('Archived frozen scientific input differs')
        state=json.loads(z.read(prefix+'status.json'));result=json.loads(z.read(prefix+'result.json'));provenance=json.loads(z.read(prefix+'provenance.json'))
        if state['stage']!='closed_parent_requires_independent_raw_audit' or receipt['source_stage']!=state['stage'] or state['Slurm_job']!=str(job) or state['source']!=entry or state['package_manifest_sha256']!=sha((package/'manifest.json').read_bytes()) or state['CPU_scientific_fallback'] or state['DFT_property_admitted']:
            raise ValueError('Recovery is not the required provisional closed parent')
        if json.loads(z.read(prefix+'frozen_manifest.json'))!=config or z.read(prefix+'executed_driver.py')!=(package/'run_sulfate_Level1_chunked_GPU_v1.py').read_bytes():raise ValueError('Actual recovery frozen execution differs')
        scheduler=z.read('source_scheduler_scontrol.txt').decode()
        for key,value in [('JobId',job),('JobName','sei_sulfate_L1_chunked_GPU'),('JobState','COMPLETED'),('NodeList',state['hostname'])]:
            if not re.search(r'(?:^|\s)'+key+'='+re.escape(str(value))+r'(?:\s|$)',scheduler):raise ValueError('Actual recovery scheduler identity differs')
        if provenance['source_closed_stages_audit_sha256']!=config['source_closed_stages_audit_sha256'] or provenance['restart_seed_CONTCAR_sha256']!=config['restart_seed_CONTCAR_sha256'] or provenance['inherited_scans_recomputed'] or not re.fullmatch(r'[a-f0-9]{64}',provenance['actual_PAW_sha256']):raise ValueError('Actual inherited source provenance differs')
        if result['source']!=entry or not result['requires_independent_raw_audit'] or result['earlier_source_scans_recomputed'] or result['DFT_property_admitted'] or not result['parent_QA_passed'] or not result['provisional_parent_and_controls_passed']:raise ValueError('Unexpected recovery admission scope')
        inherited=dict(cutoff=original['inherited_initial_cutoff_control'],kpoint=original['inherited_initial_kpoint_control'])
        if result['inherited_initial_controls']!=inherited:raise ValueError('Inherited initial scan controls differ')
        points=result['points'];labels=[p['label'] for p in points];chunks=[s for s in labels if s.startswith('relax_chunk_')]
        if not 2<=len(chunks)<=32 or chunks!=['relax_chunk_'+str(i).zfill(2) for i in range(1,len(chunks)+1)] or labels!=chunks+FINALS or receipt['closed_stages']!=len(labels):raise ValueError('Complete sequential bounded stages required')
        if json.loads(z.read(prefix+'partial_result.json'))['points']!=points:raise ValueError('Closed result and partial-stage history differ')
        actual_labels={n[len(prefix):].split('/')[0] for n in names if n.startswith(prefix) and n.endswith('/vasprun.xml')}
        if actual_labels!=set(labels):raise ValueError('Unexpected/unreported quantum stage in closed recovery')
        position=(package/'restart_seed_POSCAR').read_bytes();template=Incar.from_file(package/'template_INCAR');consecutive=0
        for saved in points:
            label=saved['label'];relax=label in chunks
            if label=='final_static':
                parent_atoms=read(io.StringIO(position.decode()),format='vasp')
                final_mesh=[max(a,b) for a,b in zip(config['selected_kmesh'],gamma_mesh(parent_atoms.cell.array,.16))]
                fine_mesh=[max(a+1,b) for a,b in zip(final_mesh,gamma_mesh(parent_atoms.cell.array,.128))]
                parent_payload=position
            cut=1050 if label=='final_cutoff_control' else 950
            mesh=config['selected_kmesh'] if relax else (fine_mesh if label=='final_kpoint_control' else final_mesh)
            inc=Incar(dict(template));inc.update(ENCUT=cut,IBRION=2 if relax else -1,ISIF=3 if relax else 2,NSW=8 if relax else 0)
            value,proof,atoms,cont,tree=audit_leaf(z,prefix+label+'/',position,inc,mesh,config,job,relax)
            if saved['ENCUT_eV']!=cut or saved['kmesh']!=mesh or any(saved[k]!=proof[k] for k in ['XML_sha256','CONTCAR_sha256','POSCAR_sha256','INCAR_sha256']) or saved['maximum_sampled_resident_KiB']!=proof['maximum_sampled_resident_KiB']:raise ValueError('Recovery output/report/input binding differs')
            if abs(value['energy_eV']-saved['energy_eV'])>1e-7 or abs(value['max_force_eV_A']-saved['max_force_eV_A'])>1e-7 or not np.allclose(value['stress_GPa'],saved['stress_GPa'],atol=1e-7,rtol=0) or saved['ionic_steps']!=proof['ionic_calculations'] or not saved['electronic_converged']:raise ValueError('Recomputed recovery derivatives differ')
            completed=json.loads(z.read(prefix+label+'/completed.json'))
            for key in ['energy_eV','max_force_eV_A','stress_GPa','ionic_steps','electronic_converged']:
                if completed[key]!=saved[key]:raise ValueError('Actual completion marker/row differs')
            values[label]=value;checks.append(dict(label=label,**proof));structures[label]=atoms
            inputs[label]=z.read(prefix+label+'/POSCAR');outputs[label]=cont;xml_hashes[label]=proof['XML_sha256']
            if relax:
                passed=value['max_force_eV_A']<=.005 and abs(np.asarray(value['stress_GPa'])).max()<=.05
                consecutive=consecutive+1 if passed else 0
                if consecutive>=2 and label!=chunks[-1]:raise ValueError('Recovery did not stop at first consecutive parent gates')
                position=cont
            else:edges[label]=checked_sampled_edges(tree)
        if consecutive<2 or result['actual_final_parent_stage']!=chunks[-1]:raise ValueError('Two consecutive evaluated parent gates were not reached')
        for label in FINALS:
            if inputs[label]!=parent_payload.replace(b'\r\n',b'\n'):raise ValueError('Final controls do not share the actual restart parent')
        reference=values['final_static']
        if reference['max_force_eV_A']>.005 or abs(np.asarray(reference['stress_GPa'])).max()>.05:raise ValueError('Actual independent static parent fails force/stress gates')
        controls={k:static_difference(reference,values[label],28) for k,label in [('cutoff','final_cutoff_control'),('kpoint','final_kpoint_control')]}
        if controls!=result['final_controls'] or not all(v['accepted'] for v in controls.values()):raise ValueError('Final independently reconstructed cut/k controls fail or differ')
        structure=AseAtomsAdaptor.get_structure(structures['final_static']);motif=screen_sulfate_motif(structure)
        if not motif['geometric_motif_passed']:raise ValueError('Final actual neutral structure fails periodic source-derived SO4 motif screen')
        distance=structure.distance_matrix.copy();np.fill_diagonal(distance,np.inf)
        if distance.min()<.6:raise ValueError('Unphysical overlap in final parent')
    return dict(case=entry['case'],recovery_campaign=CASE,material_id=entry['material_id'],formula=entry['formula'],source_job=job,source_case=entry,
                source_archive_receipt=receipt,previous_source_job=195006,source_closed_stages_audit_sha256=config['source_closed_stages_audit_sha256'],
                source_only=False,original_five_scans_and_two_relaxations_raw_reaudited=True,raw_level1_parent_and_controls_audit_passed=True,
                package=package.relative_to(ROOT).as_posix(),package_manifest_sha256=sha((package/'manifest.json').read_bytes()),
                raw_checks=checks,initial_cutoff_control=inherited['cutoff'],initial_kpoint_control=inherited['kpoint'],final_controls=controls,
                final_reference=reference,actual_final_static_XML_member=prefix+'final_static/vasprun.xml',actual_final_static_XML_sha256=xml_hashes['final_static'],
                actual_relaxed_parent_CONTCAR_member=prefix+chunks[-1]+'/CONTCAR',actual_relaxed_parent_CONTCAR_sha256=sha(parent_payload),
                actual_final_static_structure=structure.as_dict(),actual_PAW_signature=config['actual_XML_PAW_signature'],sampled_electronic_edges=edges,
                final_periodic_sulfate_motif=motif,source_CIF_properties_reassigned=False,
                electronic_scope=dict(sampled_integer_filling_only=True,band_gap_k_cutoff_converged=False,full_BZ_gap_verified=False,
                    electronic_insulation_verified=False,electronic_conductivity_assigned=False,dispersion_treatment_verified=False,
                    full_phonon_stability_verified=False,multiobjective_ranking_admitted=False),
                bounded_process_count=len(chunks),maximum_sampled_resident_KiB=max(v['maximum_sampled_resident_KiB'] for v in checks),
                restart_geometry_is_not_assumed_evaluated=True,memory_improvement_verified=False,memory_growth_root_cause_proven=False,
                elastic_tensor=None,ionic_conductivity_S_cm=None,formation_energy_eV_atom=None,new_DFT_calculations=0,
                analyzer_sha256=sha(Path(__file__).read_bytes()),checked_utc=datetime.now(timezone.utc).isoformat())

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source-only',action='store_true');p.add_argument('--receipt',type=Path);p.add_argument('--output',required=True,type=Path);args=p.parse_args()
    if args.source_only==bool(args.receipt):raise ValueError('Choose source-only or an actual terminal receipt')
    if args.output.exists():raise ValueError('Do not overwrite prior raw audits')
    result=audit(args.source_only,args.receipt.resolve() if args.receipt else None)
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    args.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(args.output),source_only=args.source_only,parent_admitted=result['raw_level1_parent_and_controls_audit_passed'])))
