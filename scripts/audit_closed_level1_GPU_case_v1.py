"""Independently audit closed scalar-PBE Level1 cases and sampled eigenvalues."""
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
import argparse,hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from pymatgen.io.vasp import Incar
from pymatgen.io.ase import AseAtomsAdaptor
from ase.geometry import find_mic
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from recorded_input_encoding_contract import require_recorded_LF_input
from gamma_mesh_contract import unshifted_gamma_mesh
from crystal_level1_contract import gamma_mesh,static_difference
from crystal_electronic_ingest import checked_sampled_edges
from vasp_runtime_precision_contract import require_actual_ediff
ROOT=Path(__file__).resolve().parents[1]
RECOVERY_BATCHES={
    'carbonate':'crystal_cohort_wave3_carbonate_recovery_GPU_v1',
    'carbonate_sulfate':'crystal_cohort_wave3_carbonate_sulfate_recovery_GPU_v1',
    'convergence':'crystal_cohort_wave3_convergence_recovery_GPU_v1',
}
FINAL_LABELS=('final_static','final_cutoff_control','final_kpoint_control')
CONTINUOUS_RECOVERY='sei_cause_repair_wave4_20261116_node_fail_20261118'
def sha(data):return hashlib.sha256(data).hexdigest()

def effective_submission(submission,index,array_job=None):
    for replacement in reversed(submission.get('scheduler_replacements',[])):
        if index in replacement['indices'] and (array_job is None or array_job==replacement['job']):
            return dict(submission,job=replacement['job'],sbatch_sha256=replacement['sbatch_sha256'],
                        eligible_nodes=replacement['eligible_nodes'])
    return submission


def same_geometry(actual,expected,tolerance=1e-6):
    if actual.get_chemical_symbols()!=expected.get_chemical_symbols() or not np.allclose(actual.cell.array,expected.cell.array,atol=1e-7,rtol=0):raise ValueError('Actual geometric cell/species differ')
    _,distance=find_mic(actual.positions-expected.positions,expected.cell,pbc=True)
    if max(distance)>tolerance:raise ValueError('Actual geometric sites differ')


def parent_passed(point):
    return bool(point['max_force_eV_A']<=.005 and np.max(abs(np.asarray(point['stress_GPa'])))<=.05)


def recovery_relax_labels(labels):
    n=len(labels)-len(FINAL_LABELS)
    chunks=[f'relax_chunk_{i:02d}' for i in range(1,n+1)]
    if not 2<=n<=40 or labels!=chunks+list(FINAL_LABELS):
        raise ValueError('Recovery needs ordered consecutive chunks and three final controls')
    return chunks


def audit_recovery_chain(labels,raw_inputs,atoms_by_label,actual,seed,cut,mesh):
    previous=read(io.StringIO(seed.decode()),format='vasp')
    consecutive=0
    for label in labels:
        same_geometry(read(io.StringIO(raw_inputs[label].decode()),format='vasp'),previous)
        point=actual[label]
        if point['ENCUT_eV']!=cut or point['kmesh']!=mesh or consecutive>=2:
            raise ValueError('Recovery departed from frozen settings or continued after passing')
        consecutive=consecutive+1 if parent_passed(point) else 0
        previous=atoms_by_label[label]
    if consecutive!=2:
        raise ValueError('Recovery did not close two consecutive force/stress gates')


def audit_case(root,receipt_path,*,review=None):
    if review not in (None,'numerical','relaxation'):
        raise ValueError('Unknown review mode')
    receipt=json.loads(receipt_path.read_bytes());case=receipt['case'];job=receipt['source_job'];archive=root/receipt['local_file']
    if not re.fullmatch(r'[A-Za-z0-9_]+',case) or not isinstance(job,int) or job<1:raise ValueError('Safe explicit case and numeric source job required')
    if archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256'] or not receipt['transfer_SHA_and_length_verified'] or receipt['licensed_payload_included']:raise ValueError('Scientific archive transfer differs')
    packages=['crystal_cohort_level1_GPU_v1','oxalate_level1_GPU_v1']
    campaign='crystal_level1_GPU_v1'
    wave=receipt.get('cohort_wave')
    batch=receipt.get('recovery_batch')
    reference=receipt.get('reference_family')
    continuous=receipt.get('continuous_recovery')==CONTINUOUS_RECOVERY
    array=wave is not None or batch is not None or reference is not None
    if continuous:
        if array or review is not None:raise ValueError('Incompatible continuous recovery audit mode')
        campaign=CONTINUOUS_RECOVERY
        packages=[campaign]
        claim_path=root/receipt['claim_file']
        claim_bytes=claim_path.read_bytes()
        if sha(claim_bytes)!=receipt['claim_sha256']:raise ValueError('Continuous claim changed')
        claim=json.loads(claim_bytes);task=claim['task'];index=task['index'];node=claim['node']
        if (task['package']!=campaign or task['id']!=f'{campaign}_{index}' or task['material']!=case
            or claim['worker_job']!=str(job) or claim['stage']!='driver_finished' or claim['exit_code']!=0
            or claim['scientific_admission'] or not claim['GPU'] or
            claim['raw_archive']!={'path':f'campaigns/sei_continuous_GPU_20261116/{task["id"]}/public_raw.zip',
                                   'bytes':receipt['bytes'],'sha256':receipt['sha256']}):
            raise ValueError('Continuous claim not bound to completed case/archive')
        ledger=(root/receipt['scheduler_file']).read_bytes()
        if sha(ledger)!=receipt['scheduler_sha256']:raise ValueError('Continuous scheduler evidence changed')
        accounting={row[0]:row[1:] for line in ledger.decode().splitlines() if len(row:=line.split('|'))==4}
        if str(job) not in accounting or accounting[str(job)][-1]!=node:raise ValueError('Continuous placement differs')
    if array:
        if reference is not None:
            if reference!='LiH' or wave is not None or batch is not None:raise ValueError('Unknown dedicated reference family')
            campaign='LiH_contact_reference_GPU_v1';packages=[campaign]
            submission_file=campaign+'_submission.json';archiver='scripts/archive_'+campaign+'.py'
        elif batch is not None:
            if wave is not None or review is not None or batch not in RECOVERY_BATCHES:raise ValueError('Unknown recovery batch or audit mode')
            campaign=RECOVERY_BATCHES[batch]
            packages=[campaign]
            submission_file=f'{campaign}_submission.json'
            archiver=f'scripts/archive_{campaign}.py'
        else:
            if wave not in (2,3,4,5):raise ValueError('Unknown Level1 archive cohort')
            packages=[f'crystal_cohort_level1_GPU_wave{wave}_v1']
            campaign=f'crystal_level1_GPU_wave{wave}_v1'
            submission_file=f'crystal_cohort_GPU_wave{wave}_submission_v1.json'
            archiver=f'scripts/archive_crystal_cohort_GPU_wave{wave}_v1.py'
        submission=json.loads((root/'results'/submission_file).read_bytes())
        package_manifest=root/'deployment'/packages[0]/'manifest.json'
        config=json.loads(package_manifest.read_bytes())
        index=receipt['index']; node=receipt['scheduler_node']
        submission=effective_submission(submission,index,receipt['array_job'])
        if not isinstance(index,int) or not 0<=index<len(config['materials']):raise ValueError('Invalid array index')
        eligible=submission.get('eligible_nodes') or [submission['node']]
        if (sha(package_manifest.read_bytes())!=submission['package_manifest_sha256']
            or receipt['array_job']!=submission['job'] or receipt['worker_exit_code']!=0
            or node not in eligible or config['materials'][index]['case']!=case
            or config['materials'][index]['material_id']!=receipt['material_id']):
            raise ValueError('Array submission, member, or node mismatch')
        if receipt['scheduler_row']!=f"{submission['job']}_{index}|{job}|COMPLETED|0:0|{node}":
            raise ValueError('Missing completed array member identity')
    prefix=f'campaigns/{campaign}/{case}/job_{job}/';checks=[];atoms_by_label={};raw_inputs={};raw_outputs={};actual={};signature=None;source_manifest=None;source_package=None
    with zipfile.ZipFile(archive) as outer:
        config=json.loads(outer.read(prefix+'frozen_manifest.json'));state=json.loads(outer.read(prefix+'status.json'))
        for name in packages:
            candidate=root/'deployment'/name
            if sha((candidate/'manifest.json').read_bytes())==state['package_manifest_sha256']:
                source_manifest=json.loads((candidate/'manifest.json').read_bytes());source_package=candidate
        if source_manifest!=config or source_package is None:raise ValueError('Actual frozen package differs from local submitted inputs')
        if continuous:
            names=outer.namelist()
            if len(set(names))!=len(names) or any(Path(n).name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'} or '..' in Path(n).parts for n in names):
                raise ValueError('Unexpected public archive members')
            if (state!=claim['scientific_worker_status'] or state['package_manifest_sha256']!=task['manifest_sha256']
                or sha(outer.read(f'deployment/{campaign}/manifest.json'))!=task['manifest_sha256']
                or config['materials'][index]['case']!=case):
                raise ValueError('Continuous archived job, manifest or index differs')
        if array:
            if sha(outer.read(f'deployment/{packages[0]}/manifest.json'))!=submission['package_manifest_sha256']:
                raise ValueError('Archived array manifest differs')
            if wave==2:
                fields=dict(re.findall(r'(?:^|\s)(\w+)=([^\s]+)',outer.read('source_scontrol.txt').decode()))
                expected=dict(JobId=str(job),ArrayJobId=str(submission['job']),ArrayTaskId=str(index),
                              JobState='COMPLETED',ExitCode='0:0',NodeList=node)
                if any(fields.get(k)!=v for k,v in expected.items()):raise ValueError('Archived wave 2 scheduler identity differs')
                if outer.read('executed_archiver.py')!=(root/archiver).read_bytes():raise ValueError('Archived wave 2 archiver differs')
            elif sha(outer.read(archiver))!=submission['archiver_sha256']:
                raise ValueError('Archived array evidence exporter differs')
        for name,digest in config['files'].items():
            if sha((source_package/name).read_bytes())!=digest:raise ValueError('Frozen scientific input/helper differs')
        entry=next(r for r in config['materials'] if r['case']==case)
        expected_stage={None:'closed_parent_requires_independent_raw_audit','numerical':'closed_parent_requires_numerical_review',
                        'relaxation':'parent_requires_further_relaxation'}[review]
        if state['source']!=entry or state['Slurm_job']!=str(job) or state['CPU_scientific_fallback'] or state['stage']!=expected_stage:raise ValueError('Actual source case differs from the requested audit stage')
        reported=json.loads(outer.read(prefix+('partial_result.json' if review=='relaxation' else 'result.json')))
        if review!='relaxation' and reported['source']!=entry:raise ValueError('Reported source case differs')
        labels=[r['label'] for r in reported['points']]
        relax_labels=recovery_relax_labels(labels) if batch is not None else ['relax1','relax2']
        if continuous:
            relax_labels=[label for label in labels if label.startswith('relax_chunk_')]
            if not 2<=len(relax_labels)<=160 or relax_labels!=[f'relax_chunk_{i:03d}' for i in range(1,len(relax_labels)+1)]:
                raise ValueError('Incomplete bounded relaxation sequence')
            found={n[len(prefix):].split('/')[0] for n in names if n.startswith(prefix) and n.endswith('/vasprun.xml')}
            if found!=set(labels) or json.loads(outer.read(prefix+'partial_result.json'))['points']!=reported['points']:
                raise ValueError('Missing or unreported continuous stages')
        required=set(relax_labels)
        if review!='relaxation':required.update(['final_static','final_cutoff_control','final_kpoint_control'])
        if len(labels)!=len(set(labels)) or not required<=set(labels):raise ValueError('Unique complete stages required')
        if outer.read(prefix+'executed_driver.py')!=(source_package/'run_crystal_cohort_level1_GPU_v1.py').read_bytes():raise ValueError('Actual frozen driver differs')
        source=read(source_package/entry['POSCAR'],format='vasp');counts=Counter(source.get_chemical_symbols())
        signature=[dict(atomspertype=counts[element],element=element,valence=paw['ZVAL'],pseudopotential=paw['TITEL']) for element,paw in zip(entry['species_order'],entry['PAW_metadata'])]
        if json.loads(outer.read(prefix+'paw_metadata.json'))!=entry['PAW_metadata']:raise ValueError('Actual selected PAW metadata differs')
        for row in reported['points']:
            label=row['label'];leaf_prefix=prefix+label+'/'
            with tempfile.TemporaryDirectory() as tmp:
                leaf=Path(tmp)
                for name in ['POSCAR','INCAR','KPOINTS','CONTCAR','vasprun.xml']:(leaf/name).write_bytes(outer.read(leaf_prefix+name))
                xml=(leaf/'vasprun.xml').read_bytes()
                if sha(xml)!=row['XML_sha256'] or sha((leaf/'CONTCAR').read_bytes())!=row['CONTCAR_sha256']:raise ValueError('Reported output hashes differ from actual quantum files')
                require_same_paw(xml,signature);require_normal_gpu_termination(outer.read(leaf_prefix+'OUTCAR'),outer.read(leaf_prefix+'vasp.stdout'))
                backend=json.loads(outer.read(leaf_prefix+'GPU_backend.json'))
                if backend['binary_sha256']!=config['required_GPU_binary_sha256'] or backend['CPU_fallback_allowed'] or backend['Slurm_job_id']!=str(job) or not backend['CUDA_VISIBLE_DEVICES']:raise ValueError('Actual Slurm GPU backend differs')
                q=charge_and_result(leaf);tree=ET.fromstring(xml);inc=Incar.from_file(leaf/'INCAR');mesh=unshifted_gamma_mesh((leaf/'KPOINTS').read_text())
                def parameter(name):
                    node=tree.find("parameters//i[@name='"+name+"']")
                    if node is None:raise ValueError('Missing actual XML parameter '+name)
                    return node.text.strip()
                relax=label in relax_labels
                expected_branch=[2,3,2 if continuous else 8 if batch is not None else 240] if relax else [-1,2,0]
                if [inc[k] for k in ['IBRION','ISIF','NSW']]!=expected_branch or [int(parameter(k)) for k in ['IBRION','ISIF','NSW']]!=expected_branch:raise ValueError('Actual scientific stage branch differs')
                if inc['ENCUT']!=row['ENCUT_eV'] or float(parameter('ENMAX'))!=row['ENCUT_eV'] or mesh!=row['kmesh'] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=mesh:raise ValueError('Actual cut/k differ')
                ediff=1e-9 if continuous else 1e-8
                if continuous:require_actual_ediff(outer.read(leaf_prefix+'OUTCAR'),ediff,parameter('EDIFF'))
                if inc['EDIFF']!=ediff or (not continuous and float(parameter('EDIFF'))!=ediff) or inc['ISPIN']!=1 or int(parameter('ISPIN'))!=1 or str(inc['GGA']).upper()!='PE' or parameter('GGA').upper()!='PE':raise ValueError('Actual scalar PBE precision differs')
                if inc['ISMEAR']!=0 or inc['SIGMA']!=.05 or int(parameter('ISMEAR'))!=0 or float(parameter('SIGMA'))!=.05 or inc['ISYM']!=2 or int(parameter('ISYM'))!=2 or inc['NELM']!=160 or int(parameter('NELM'))!=160:raise ValueError('Actual smearing/symmetry/SCF limit differs')
                if str(inc['ALGO']).lower()!='normal' or str(inc['PREC']).lower()!='accurate' or inc['LREAL'] is not False or not inc['LASPH'] or not inc['ADDGRID']:raise ValueError('Actual precision/grid branch differs')
                ediffg=0 if continuous and relax else -.003
                potim=.1 if continuous else .2
                if inc['EDIFFG']!=ediffg or inc['POTIM']!=potim or float(parameter('EDIFFG'))!=ediffg or float(parameter('POTIM'))!=potim:raise ValueError('Actual ionic protocol differs')
                for key in ['LHFCALC','LSORBIT','LNONCOLLINEAR','LDAU']:
                    if parameter(key).upper() not in ['F','FALSE','.FALSE.']:raise ValueError('Actual Hamiltonian branch changed')
                if q['charge_e']!=0 or q['NELECT']!=entry['NELECT'] or len(q['forces_eV_A'])!=entry['atoms']:raise ValueError('Actual neutral composition differs')
                initial=read(leaf/'POSCAR',format='vasp');final=read(leaf/'vasprun.xml',format='vasp-xml');contcar=read(leaf/'CONTCAR',format='vasp')
                if continuous:
                    steps=tree.findall('calculation')
                    if not 1<=len(steps)<=(2 if relax else 1) or len(steps)!=row['ionic_steps'] or any(not 0<len(s.findall('scstep'))<160 for s in steps):
                        raise ValueError('Actual ionic/SCF step sequence differs')
                    if contcar.get_chemical_symbols()!=final.get_chemical_symbols() or not np.isfinite(contcar.positions).all() or not np.isfinite(contcar.cell.array).all() or np.linalg.det(contcar.cell.array)<=0:
                        raise ValueError('Invalid restart geometry')
                if not continuous or not relax:same_geometry(final,contcar)
                if not relax:same_geometry(final,initial)
                if Counter(final.get_chemical_symbols())!=counts:raise ValueError('Actual source composition changed')
                force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=np.asarray(q['stress_VASP_kbar'])*.1
                if not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(stress).all() or abs(force-row['max_force_eV_A'])>1e-7 or abs(q['energy_eV']-row['energy_eV'])>1e-7 or not np.allclose(stress,row['stress_GPa'],atol=1e-7,rtol=0):raise ValueError('Actual derivatives differ from reported values')
                free=float(tree.findall('calculation')[-1].find("energy/i[@name='e_fr_energy']").text)
                if not np.isfinite(q['energy_eV']) or abs(free-q['energy_eV'])/entry['atoms']>.0001:raise ValueError('Energy derivative semantics differ')
                raw_inputs[label]=outer.read(leaf_prefix+'POSCAR');raw_outputs[label]=outer.read(leaf_prefix+'CONTCAR');atoms_by_label[label]=contcar if continuous and relax else final
                actual[label]=dict(energy_eV=q['energy_eV'],stress_GPa=stress.tolist(),max_force_eV_A=force,ENCUT_eV=row['ENCUT_eV'],kmesh=mesh)
                checks.append(dict(label=label,XML_sha256=sha(xml),CONTCAR_sha256=sha(raw_outputs[label]),actual_energy_eV=q['energy_eV'],actual_max_force_eV_A=force,actual_max_stress_component_GPa=float(abs(stress).max()),actual_charge_e=q['charge_e'],actual_NELECT=q['NELECT'],actual_XML_PAW_signature=signature,normal_GPU_termination_verified=True,all_SCF_steps_verified=True,actual_GPU_backend=backend))
        if batch is not None:
            recovery=entry['recovery']
            seed=(source_package/entry['case']/'restart_seed_POSCAR').read_bytes()
            proof=(source_package/entry['case']/'source_audit.json').read_bytes()
            for filename,data in [('restart_seed_POSCAR',seed),('source_audit.json',proof)]:
                if outer.read(f'deployment/{packages[0]}/{entry["case"]}/{filename}')!=data:
                    raise ValueError('Archived recovery lineage differs')
            if sha(seed)!=recovery['seed_sha256'] or json.loads(proof)!=recovery:
                raise ValueError('Frozen recovery proof or seed changed')
            chosen=recovery['selected_cutoff_eV']
            selected_mesh=recovery['selected_kmesh']
            audit_recovery_chain(relax_labels,raw_inputs,atoms_by_label,actual,seed,chosen,selected_mesh)
            first_cut=recovery['cutoff_control'];first_k=recovery['kpoint_control']
            if reported['initial_cutoff_control']!=first_cut or reported['initial_kpoint_control']!=first_k:
                raise ValueError('Archived source controls changed')
            parent_label=relax_labels[-1]
        else:
            # Reconstruct the frozen adaptive convergence sequence and geometry chain.
            cuts=[r for r in reported['points'] if r['label'].startswith('cut')];ks=[r for r in reported['points'] if r['label'].startswith('kspacing_')]
            if len(cuts)<2 or [r['ENCUT_eV'] for r in cuts]!=config['cutoffs_eV'][:len(cuts)] or not ks:raise ValueError('Incomplete source cut/k scan')
            chosen=cuts[-1]['ENCUT_eV'];initial_mesh=gamma_mesh(source.cell.array,.20)
            for row in cuts:
                if row['kmesh']!=initial_mesh:raise ValueError('Cutoff scan changed its frozen mesh')
            first_cut=static_difference(actual[cuts[-2]['label']],actual[cuts[-1]['label']],entry['atoms'])
            previous=cuts[-1]['label']
            for row in ks:
                if row['ENCUT_eV']!=chosen:raise ValueError('K scan also changed cutoff')
                spacing=float(row['label'].split('_',1)[1])
                if row['kmesh']!=gamma_mesh(source.cell.array,spacing):raise ValueError('K scan differs from frozen reciprocal spacing')
                first_k=static_difference(actual[previous],actual[row['label']],entry['atoms']);previous=row['label']
            if not first_cut['accepted'] or not first_k['accepted']:raise ValueError('Reconstructed initial cut/k control failed')
            if review!='relaxation' and (first_cut!=reported['initial_cutoff_control'] or first_k!=reported['initial_kpoint_control']):
                raise ValueError('Reconstructed initial cut/k control differs')
            for label in [r['label'] for r in cuts+ks]+([] if continuous else ['relax1']):
                expected=(source_package/entry['POSCAR']).read_bytes()
                if raw_inputs[label]!=expected:require_recorded_LF_input('POSCAR',expected,raw_inputs[label],sha(expected),json.loads(outer.read(prefix+label+'/input_text_encoding.json')))
            if continuous:
                recovery=entry['node_fail_source']
                source_job=recovery['source_job']
                if recovery!=task['source'] or accounting.get(str(source_job),[None])[0]!='NODE_FAIL':
                    raise ValueError('Missing node failure lineage')
                previous=root/'results/node_fail_recovery_20261118'/str(source_job)/case
                seed=(source_package/entry['restart_POSCAR']).read_bytes()
                if (seed!=(previous/'CONTCAR').read_bytes() or sha(seed)!=recovery['seed_sha256']
                    or sha((previous/'vasprun.xml').read_bytes())!=recovery['XML_sha256']
                    or outer.read(f'deployment/{campaign}/{entry["restart_POSCAR"]}')!=seed):
                    raise ValueError('Geometry-only restart differs from captured source')
                if labels!=[r['label'] for r in cuts+ks]+relax_labels+list(FINAL_LABELS):
                    raise ValueError('Unexpected continuous stage order')
                audit_recovery_chain(relax_labels,raw_inputs,atoms_by_label,actual,seed,chosen,ks[-1]['kmesh'])
                parent_label=relax_labels[-1]
            else:
                same_geometry(read(io.StringIO(raw_inputs['relax2'].decode()),format='vasp'),atoms_by_label['relax1'])
                parent_label='relax2'
            for label in relax_labels:
                if actual[label]['ENCUT_eV']!=chosen or actual[label]['kmesh']!=ks[-1]['kmesh']:raise ValueError('Relaxation does not use the converged source setting')
            review_evidence=dict(source_job=job,case=case,material_id=entry['material_id'],source_case=entry,
                                 source_archive_receipt=receipt,source_stage=expected_stage,raw_checks=checks,
                                 initial_cutoff_control=first_cut,initial_kpoint_control=first_k,
                                 restart_member=prefix+parent_label+'/CONTCAR',restart_sha256=sha(raw_outputs[parent_label]),
                                 raw_level1_parent_and_controls_audit_passed=False,scientific_admission=False)
            parent=actual[parent_label]
            if review=='relaxation':
                if state['parent']!=next(r for r in reported['points'] if r['label']=='relax2') or (parent['max_force_eV_A']<=.005 and np.max(abs(np.asarray(parent['stress_GPa'])))<=.05):
                    raise ValueError('Archived parent relaxation failure differs')
                return dict(review_evidence,parent_actual=parent)
        for label in ['final_static','final_cutoff_control','final_kpoint_control']:same_geometry(read(io.StringIO(raw_inputs[label].decode()),format='vasp'),atoms_by_label[parent_label])
        parent_gates={label:actual[label]['max_force_eV_A']<=.005 and np.max(abs(np.asarray(actual[label]['stress_GPa'])))<=.05
                      for label in [parent_label,'final_static']}
        if not parent_gates[parent_label] or bool(parent_gates['final_static'])!=reported['parent_QA_passed']:
            raise ValueError('Actual parent force/stress gates differ from archived stage')
        controls={key:static_difference(actual['final_static'],actual[label],entry['atoms']) for key,label in [('cutoff','final_cutoff_control'),('kpoint','final_kpoint_control')]}
        passed=bool(parent_gates['final_static'] and all(r['accepted'] for r in controls.values()))
        if controls!=reported['final_controls'] or passed!=(review is None) or passed!=reported['provisional_parent_and_controls_passed']:
            raise ValueError('Actual final-geometry numerical checks differ')
        if actual['final_cutoff_control']['ENCUT_eV']!=chosen+100 or actual['final_cutoff_control']['kmesh']!=actual['final_static']['kmesh'] or actual['final_kpoint_control']['ENCUT_eV']!=chosen:raise ValueError('Final cut/k controls changed multiple settings')
        final_mesh=[max(a,b) for a,b in zip(selected_mesh if batch is not None else ks[-1]['kmesh'],gamma_mesh(atoms_by_label[parent_label].cell.array,.16))]
        fine_mesh=[max(a+1,b) for a,b in zip(final_mesh,gamma_mesh(atoms_by_label[parent_label].cell.array,.128))]
        if actual['final_static']['ENCUT_eV']!=chosen or actual['final_static']['kmesh']!=final_mesh or actual['final_kpoint_control']['kmesh']!=fine_mesh:raise ValueError('Final reference/refined mesh differs from frozen protocol')
        if review=='numerical':
            return dict(review_evidence,parent_gates={k:bool(v) for k,v in parent_gates.items()},
                        final_controls=controls,final_actual={k:v for k,v in actual.items() if k.startswith('final_')})
        edges={}
        for label in ['final_static','final_cutoff_control','final_kpoint_control']:
            edges[label]=checked_sampled_edges(ET.fromstring(outer.read(prefix+label+'/vasprun.xml')))
        final_member=prefix+'final_static/vasprun.xml';parent_member=prefix+parent_label+'/CONTCAR'
        report=dict(case=case,material_id=entry['material_id'],formula=entry['formula'],source_job=job,source_case=entry,source_archive_receipt=receipt,
            package=source_package.relative_to(root).as_posix(),package_manifest_sha256=state['package_manifest_sha256'],raw_level1_parent_and_controls_audit_passed=True,
            raw_checks=checks,initial_cutoff_control=first_cut,initial_kpoint_control=first_k,final_controls=controls,
            final_reference=actual['final_static'],actual_final_static_XML_member=final_member,actual_final_static_XML_sha256=sha(outer.read(final_member)),
            actual_relaxed_parent_CONTCAR_member=parent_member,actual_relaxed_parent_CONTCAR_sha256=sha(outer.read(parent_member)),
            actual_final_static_structure=AseAtomsAdaptor.get_structure(atoms_by_label['final_static']).as_dict(),
            actual_PAW_signature=signature,sampled_electronic_edges=edges,source_CIF_properties_reassigned=False,
            electronic_scope=dict(sampled_integer_filling_only=True,band_gap_k_cutoff_converged=False,full_BZ_gap_verified=False,electronic_insulation_verified=False,electronic_conductivity_assigned=False,dispersion_treatment_verified=False,full_phonon_stability_verified=False,multiobjective_ranking_admitted=False),
            elastic_tensor=None,ionic_conductivity_S_cm=None,formation_energy_eV_atom=None,energy_above_hull_eV_atom=None,new_DFT_calculations=0,
            analyzer_sha256=sha(Path(__file__).read_bytes()),checked_utc=datetime.now(timezone.utc).isoformat())
    if batch is not None or continuous:
        report.update(recovery_campaign=campaign,bounded_process_count=len(relax_labels),
                      source_geometry_recovery=entry['node_fail_source' if continuous else 'recovery'])
    if wave == 5:
        report['electronic_scope']['SOC_sensitivity_review_required']=True
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--receipt',type=Path,required=True);p.add_argument('--output',type=Path);args=p.parse_args();args.receipt=args.receipt.resolve()
    out=args.output.resolve() if args.output else args.receipt.parent/'analysis.json'
    if out.exists():raise ValueError('Do not overwrite an existing scientific audit')
    report=audit_case(ROOT,args.receipt)
    out.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');out.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=out.relative_to(ROOT).as_posix(),case=report['case'],raw_stages_verified=len(report['raw_checks']),final_sampled_gap_eV=report['sampled_electronic_edges']['final_static']['integer_filling_indirect_gap_eV'],parent_and_controls_verified=True,full_insulation_or_phase_stability_admitted=False)))
