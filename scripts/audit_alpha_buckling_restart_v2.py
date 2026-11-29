"""Audit geometry-only alpha continuation with unchanged original numerical gates."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from audit_softmode_precision_job import audit_job
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result
from recorded_input_encoding_contract import require_recorded_LF_input
from gamma_mesh_contract import unshifted_gamma_mesh
from audit_LiF_symmetry_generator_outputs import gpu_activity
ROOT=Path(__file__).resolve().parents[1]
JOB='alpha_Li3N_buckling_restart_V100_v2_20261108'
SOURCE_JOB='alpha_Li3N_softmode_precision_V100_v1_20261106'
BINARY='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2'

def sha(data):return hashlib.sha256(data).hexdigest()

def checkpoint(manifest,job):
    obj=json.loads(manifest.read_bytes());entries=[e for e in obj['checkpoints'] if e['job']==job]
    if len(entries)!=1:raise ValueError('Unique explicit scientific checkpoint required')
    entry=entries[0];archive=manifest.parent/entry['local_file']
    if archive.stat().st_size!=entry['bytes'] or sha(archive.read_bytes())!=entry['sha256'] or entry['licensed_PAW_or_binaries_included']:
        raise ValueError('Checkpoint transfer or payload scope differs')
    return entry,archive

def mode_coordinate(atoms,center,direction):
    if atoms.get_chemical_symbols()!=center.get_chemical_symbols() or not np.allclose(atoms.cell.array,center.cell.array,atol=1e-7,rtol=0):raise ValueError('Mode coordinate requires same fixed cell/species')
    displacement,_=find_mic(atoms.positions-center.positions,center.cell,pbc=True)
    translation=displacement.mean(axis=0);relative=displacement-translation
    amplitude=float(np.sum(relative*direction)/np.sum(direction**2))
    residual=relative-amplitude*direction
    return dict(projected_mode_amplitude_A=amplitude,rigid_translation_A=translation.tolist(),
        maximum_atom_displacement_from_center_A=float(np.linalg.norm(relative,axis=1).max()),
        orthogonal_mode_displacement_RMS_A=float(np.sqrt(np.mean(np.sum(residual**2,axis=1)))),
        interpretation='Minimum-image geometric projection; not an unwrapped dynamical trajectory or diffusion length')

def preflight(manifest,source_manifest):
    entry,archive=checkpoint(manifest,JOB);source_entry,source_archive=checkpoint(source_manifest,SOURCE_JOB)
    package=ROOT/'deployment/alpha_Li3N_buckling_restart_v2';payload=(package/'manifest.json').read_bytes();config=json.loads(payload)
    submission=json.loads((ROOT/'results/alpha_buckling_restart_submission_v2.json').read_bytes())
    if sha(payload)!=submission['package_manifest_sha256']:raise ValueError('Submitted neutral relaxation package differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen neutral input differs')
    helper=ROOT/'deployment/alpha_softmode_followup_v1';helper_bytes=(helper/'manifest.json').read_bytes()
    if sha(helper_bytes)!=config['required_softmode_precision']['helper_manifest_sha256'] or sha(helper_bytes)!=json.loads((ROOT/'results/alpha_conditional_followup_v1_submission.json').read_bytes())['helper_manifest_sha256']:raise ValueError('Frozen conditional helper differs')
    for name,digest in json.loads(helper_bytes)['files'].items():
        if sha((helper/name).read_bytes())!=digest:raise ValueError('Frozen launch gate helper changed')
    precision=ROOT/'deployment/alpha_Li3N_softmode_precision_v1'
    if sha((precision/'manifest.json').read_bytes())!=config['required_softmode_precision']['source_package_manifest_sha256']:raise ValueError('Precision source package differs')
    actual=audit_job(ROOT,SOURCE_JOB,source_archive)
    saved_path=ROOT/'results/alpha_precision_complete_raw_audit_v2_20261107.json';saved=json.loads(saved_path.read_bytes())
    if actual!=saved or not actual['precision_curvature_accepted'] or not actual['actual_all_twelve_raw_calls_verified']:raise ValueError('Complete actual precision evidence differs or failed')
    original=ROOT/'deployment/alpha_Li3N_buckling_ionic_relax_v1'
    original_config=json.loads((original/'manifest.json').read_bytes())
    for name,digest in original_config['files'].items():
        if sha((original/name).read_bytes())!=digest:raise ValueError('Original frozen input changed')
    if config['required_softmode_precision']!=original_config['required_softmode_precision']:raise ValueError('Original precision gate changed')
    for name in ['INCAR','KPOINTS']:
        if (package/'ionic_relaxation'/name).read_bytes()!=(original/'ionic_relaxation'/name).read_bytes():raise ValueError('Continuation changed numerical protocol')
    interrupted_manifest=ROOT/'results/V100_interrupted_leaf_evidence_20261108/manifest.json'
    entries=[e for e in json.loads(interrupted_manifest.read_bytes()) if e['job']==config['metadata']['previous_interrupted_job']]
    if len(entries)!=1:raise ValueError('Unique interrupted geometry source required')
    interrupted=entries[0];interrupted_archive=ROOT/interrupted['local_file']
    if interrupted['quantum_final_admission'] or interrupted['licensed_payload_included'] or interrupted_archive.stat().st_size!=interrupted['bytes'] or sha(interrupted_archive.read_bytes())!=interrupted['sha256']:raise ValueError('Interrupted source transfer or admission differs')
    with zipfile.ZipFile(interrupted_archive) as source_zip:
        names=[n for n in source_zip.namelist() if Path(n).name=='CONTCAR']
        if len(names)!=1:raise ValueError('Unique interrupted CONTCAR required')
        seed_bytes=source_zip.read(names[0])
    if seed_bytes!=(package/'ionic_relaxation/POSCAR').read_bytes() or sha(seed_bytes)!=config['metadata']['restart_seed_sha256'] or config['metadata']['restart_seed_quantum_derivatives_admitted']:raise ValueError('Continuation seed not geometry-only interrupted CONTCAR')
    direction=np.asarray(json.loads((precision/'manifest.json').read_bytes())['metadata']['direction_max_atom_normalized'])
    center=read(precision/'joint_center/POSCAR',format='vasp');seed=read(package/'ionic_relaxation/POSCAR',format='vasp')
    coordinate=mode_coordinate(seed,center,direction)
    distances=seed.get_all_distances(mic=True);np.fill_diagonal(distances,np.inf)
    if not np.isfinite(seed.positions).all() or float(distances.min())<=.6:raise ValueError('Invalid continuation geometry')
    prefix='queue/'+JOB+'/'
    with zipfile.ZipFile(archive) as z:
        state=json.loads(z.read(prefix+'status.json'));provenance=json.loads(z.read(prefix+'provenance.json'));backend=json.loads(z.read(prefix+'backend_approval.json'))
        if provenance['package']!=config or provenance['PAW_sha256']!=config['expected_PAW_sha256'] or not backend['accepted'] or backend['binary_sha256']!=BINARY:raise ValueError('Actual package/PAW/approved GPU backend differs')
        if sha(z.read(prefix+'executed_script.py'))!=submission['worker_sha256']:raise ValueError('Actual frozen worker differs')
        if state['CPU_scientific_fallback'] or state['physical_gpu']!=0 or state['GPU_UUID']!=provenance['GPU_UUID'] or provenance['environment']['CUDA_VISIBLE_DEVICES']!=provenance['GPU_UUID']:raise ValueError('Actual neutral GPU placement differs')
        gate=json.loads(z.read(prefix+'conditional_precision_gate.json'))
        for key in ['scans','comparisons','precision_curvature_accepted','actual_all_twelve_raw_calls_verified','package_manifest_sha256','PAW_sha256','raw_result_sha256']:
            if gate[key]!=actual[key]:raise ValueError('Executed launch gate differs from independently reaudited source: '+key)
    with zipfile.ZipFile(source_archive) as z:
        result=json.loads(z.read('queue/'+SOURCE_JOB+'/result.json'))
        source_rows={r['endpoint']:r for r in result['results']}
    report=dict(job=JOB,source_checkpoint=entry,source_precision_checkpoint=source_entry,
        package_manifest_sha256=sha(payload),actual_twelve_source_calls_reaudited=True,actual_executed_conditional_gate_matches=True,
        submitted_seed_interrupted_CONTCAR_byte_binding_verified=True,interrupted_seed_derivatives_admitted=False,interrupted_source_archive_sha256=interrupted['sha256'],seed_mode_coordinate=coordinate,
        source_precision_raw_audit_file=saved_path.relative_to(ROOT).as_posix(),source_precision_raw_audit_sha256=sha(saved_path.read_bytes()),
        source_joint_center_energy_eV=source_rows['joint_center']['energy_eV'],source_joint_plus_seed_energy_eV=source_rows['joint_plus']['energy_eV'],
        neutral_relaxation_outputs_verified=0,strict_stationary_geometry_gate_passed=False,full_Hessian_verified=False,
        full_cell_relaxation_verified=False,stable_phase_proven=False,ionic_conductivity_S_cm=None,NEB_pair_admitted=False,
        source_only=True,analyzer_sha256=sha(Path(__file__).read_bytes()),checked_utc=datetime.now(timezone.utc).isoformat())
    return report,config,archive,center,direction

def audit(manifest,source_manifest):
    report,config,archive,center,direction=preflight(manifest,source_manifest)
    prefix='queue/'+JOB+'/';label='ionic_relaxation';package=ROOT/'deployment/alpha_Li3N_buckling_restart_v2'
    with zipfile.ZipFile(archive) as outer:
        raw_name=prefix+label+'_raw.zip'
        if raw_name not in outer.namelist():raise ValueError('No closed neutral relaxation output; keep the existing live handle')
        names=set(outer.namelist());result_name=prefix+('result.json' if prefix+'result.json' in names else 'partial_result.json')
        rows=json.loads(outer.read(result_name))['results']
        if len(rows)!=1 or rows[0]['source_record']!=config['records'][0] or rows[0]['endpoint']!=label:raise ValueError('Unique closed actual relaxation required')
        saved=rows[0];provenance=json.loads(outer.read(prefix+'provenance.json'))
        activity=gpu_activity(json.loads(outer.read(prefix+label+'_GPU_use.json')),provenance['GPU_UUID'])
        raw_bytes=outer.read(raw_name)
        with zipfile.ZipFile(io.BytesIO(raw_bytes)) as raw,tempfile.TemporaryDirectory() as tmp:
            if any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for n in raw.namelist()):raise ValueError('Unexpected licensed/cache payload')
            leaf=Path(tmp);encoding=json.loads(raw.read('input_text_encoding.json'))
            for name in ['POSCAR','INCAR','KPOINTS']:
                payload=raw.read(name);require_recorded_LF_input(name,(package/label/name).read_bytes(),payload,config['files'][label+'/'+name],encoding);(leaf/name).write_bytes(payload)
            xml=raw.read('vasprun.xml');(leaf/'vasprun.xml').write_bytes(xml);(leaf/'CONTCAR').write_bytes(raw.read('CONTCAR'))
            if sha(xml)!=saved['XML_sha256'] or sha(raw.read('CONTCAR'))!=saved['CONTCAR_sha256']:raise ValueError('Reported closed outputs differ')
            require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'))
            signature=[dict(atomspertype=3,element='Li',valence=3.0,pseudopotential='PAW_PBE Li_sv 10Sep2004'),dict(atomspertype=1,element='N',valence=5.0,pseudopotential='PAW_PBE N 08Apr2002')]
            require_same_paw(xml,signature);q=charge_and_result(leaf);tree=ET.fromstring(xml)
            initial=read(leaf/'POSCAR',format='vasp');final=read(leaf/'vasprun.xml',format='vasp-xml');contcar=read(leaf/'CONTCAR',format='vasp')
            if q['charge_e']!=0 or q['NELECT']!=14 or final.get_chemical_symbols()!=['Li']*3+['N'] or contcar.get_chemical_symbols()!=final.get_chemical_symbols():raise ValueError('Not the original four-atom neutral model')
            for atoms in [final,contcar]:
                if not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Fixed cell changed')
            _,distance=find_mic(final.positions-contcar.positions,final.cell,pbc=True)
            if max(distance)>1e-6:raise ValueError('Final CONTCAR/XML mismatch')
            inc=Incar.from_file(leaf/'INCAR')
            def parameter(key):
                item=tree.find("parameters//i[@name='"+key+"']")
                if item is None:raise ValueError('Actual XML parameter absent: '+key)
                return item.text.strip()
            for key,value in [('IBRION',2),('ISIF',2),('NSW',240),('ISPIN',1),('ISYM',0),('ISMEAR',0),('NELM',160)]:
                if int(inc[key])!=value or int(parameter(key))!=value:raise ValueError('Actual relaxation protocol differs: '+key)
            for key,value in [('POTIM',.15),('EDIFFG',-.0001),('SIGMA',.05)]:
                if abs(float(inc[key])-value)>1e-12 or abs(float(parameter(key))-value)>1e-12:raise ValueError('Actual ionic settings differ: '+key)
            runtime=re.search(r'\bEDIFF\s*=\s*([^\s]+)\s+stopping-criterion for ELM',raw.read('OUTCAR').decode(errors='replace'))
            if runtime is None or float(runtime.group(1))!=1e-9 or inc['EDIFF']!=1e-9:raise ValueError('Actual EDIFF differs; XML may round it to zero')
            if inc['ENCUT']!=1150 or float(parameter('ENMAX'))!=1150 or unshifted_gamma_mesh((leaf/'KPOINTS').read_text())!=[17,17,15] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=[17,17,15]:raise ValueError('Actual precision cut/k differs')
            if parameter('GGA').upper()!='PE' or any(parameter(k).upper() not in ['F','FALSE','.FALSE.'] for k in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']):raise ValueError('Actual Hamiltonian differs')
            steps=tree.findall('calculation');iterations=[len(s.findall('scstep')) for s in steps]
            if not iterations or any(n<=0 or n>=160 for n in iterations):raise ValueError('An ionic SCF did not close')
            for step in steps:
                basis=np.array([[float(v) for v in row.text.split()] for row in step.findall("structure/crystal/varray[@name='basis']/v")])
                if not np.allclose(basis,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('An intermediate ionic step changed the fixed cell')
            force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=np.asarray(q['stress_VASP_kbar'])*.1
            free=float(steps[-1].find("energy/i[@name='e_fr_energy']").text)
            if not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(stress).all() or not np.isfinite(q['energy_eV']) or abs(free-q['energy_eV'])/4>.0001:raise ValueError('Nonfinite or inconsistent derivative-energy semantics')
            if abs(force-saved['max_force_eV_A'])>1e-10 or abs(q['energy_eV']-saved['energy_eV'])>1e-10:raise ValueError('Actual final derivatives differ from report')
            coordinate=mode_coordinate(final,center,direction)
            report.update(source_only=False,neutral_relaxation_outputs_verified=1,actual_raw_relaxation_audited=True,actual_charge_e=0,actual_NELECT=14,
                actual_XML_PAW_signature=signature,actual_GPU_activity=activity,normal_GPU_termination_verified=True,all_ionic_SCF_steps_verified=True,
                energy_eV=q['energy_eV'],max_force_eV_A=force,stress_compressive_GPa=stress.tolist(),
                maximum_stress_component_GPa=float(abs(stress).max()),strict_stationary_geometry_gate_passed=force<=config['force_acceptance_eV_A'],
                force_limit_eV_A=config['force_acceptance_eV_A'],ionic_steps=len(steps),maximum_SCF_iterations=max(iterations),
                energy_change_from_matched_joint_center_eV=q['energy_eV']-report['source_joint_center_energy_eV'],
                energy_change_from_ancestor_joint_plus_static_eV=q['energy_eV']-report['source_joint_plus_seed_energy_eV'],
                final_mode_coordinate=coordinate,XML_sha256=sha(xml),CONTCAR_sha256=sha(raw.read('CONTCAR')),raw_archive_sha256=sha(raw_bytes),
                scope='Fixed-cell all-ion neutral relaxation only; stationary forces do not establish positive Hessian, variable-cell equilibrium, a stable phase or transferable charged migration labels')
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--manifest',type=Path,required=True);p.add_argument('--source-manifest',type=Path,default=ROOT/'results/dedicated_checkpoints/20261107T132730Z/manifest.json');p.add_argument('--source-only',action='store_true');p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    if args.output.exists():raise ValueError('Do not overwrite an existing audit')
    report=preflight(args.manifest.resolve(),args.source_manifest.resolve())[0] if args.source_only else audit(args.manifest.resolve(),args.source_manifest.resolve())
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    args.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(args.output),source_only=report['source_only'],actual_twelve_source_calls_reaudited=True,neutral_relaxation_outputs_verified=report['neutral_relaxation_outputs_verified'],stable_phase_proven=False)))
