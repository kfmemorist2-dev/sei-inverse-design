"""Independent raw audit of the unrelaxed charged seed; never an endpoint/barrier label."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,io,json,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from pymatgen.core import Structure
from audit_Level1_parent_native_case_v1 import parent_preflight
from audit_vacancy_endpoints import identify_vacancy
from audit_LiF_symmetry_generator_outputs import static_raw
from crystal_level1_contract import static_difference
ROOT=Path(__file__).resolve().parents[1]

def sha(payload):return hashlib.sha256(payload).hexdigest()

def preflight():
    _,_,parent_audit,parent=parent_preflight()
    package=ROOT/'deployment/LiCl_charged_seed_static_GPU_v1';payload=(package/'manifest.json').read_bytes();config=json.loads(payload);meta=config['metadata']
    receipt=json.loads((ROOT/'results/LiCl_charged_seed_static_GPU_submission.json').read_bytes())
    if sha(payload)!=receipt['package_manifest_sha256'] or meta['source_parent_CONTCAR_sha256']!=sha(parent) or receipt['source_parent_CONTCAR_sha256']!=sha(parent):raise ValueError('Submitted charged source parent/package differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen charged-seed file differs')
    source_path=ROOT/meta['source_Level1_raw_audit']
    if sha(source_path.read_bytes())!=meta['source_Level1_raw_audit_sha256'] or meta['source_Level1_raw_audit_sha256']!=receipt['source_Level1_raw_audit_sha256']:raise ValueError('Submitted independent source audit differs')
    actual=Structure.from_str(parent.decode(),fmt='poscar');actual.make_supercell([3,3,3]);perfect=Structure.from_file(package/'perfect_reference_POSCAR');seed=Structure.from_file(package/'charged_seed_POSCAR')
    if perfect.species!=actual.species or not np.allclose(perfect.lattice.matrix,actual.lattice.matrix,atol=1e-12,rtol=0) or not np.allclose(perfect.frac_coords,actual.frac_coords,atol=1e-12,rtol=0):raise ValueError('Charged pristine supercell is not the actual source parent')
    vacancy=identify_vacancy(perfect,seed)
    if vacancy['vacancy_site_in_pristine']!=meta['vacancy_site_in_perfect'] or vacancy['Li_assignment_max_A']>1e-8 or len(seed)!=53 or seed.composition.get_el_amt_dict()!={'Li':26.,'Cl':27.}:raise ValueError('Actual seed vacancy identity/composition differs')
    if meta['charge_e']!=-1 or meta['NELECT']!=268 or 26*3+27*7-meta['NELECT']!=-1:raise ValueError('Charged electron model differs')
    return package,config,receipt,parent_audit,dict(source_actual_parent_CONTCAR_sha256=sha(parent),perfect_parent_supercell_geometry_verified=True,actual_source_parent_raw_reaudited=True,vacancy_identity=vacancy,charge_e=-1,NELECT=268,atoms=53)

def stage_bytes(outer,prefix):
    """Repackage original public bytes in memory for the existing raw parser."""
    stream=io.BytesIO()
    with zipfile.ZipFile(stream,'w',zipfile.ZIP_STORED) as z:
        for name in ['INCAR','KPOINTS','POSCAR','vasprun.xml','OUTCAR','vasp.stdout','input_text_encoding.json']:
            z.writestr(name,outer.read(prefix+name))
    return stream.getvalue()

def audit(receipt_path):
    package,config,submission,_,source=preflight();receipt=json.loads(receipt_path.read_bytes());job=submission['Slurm_job']
    if receipt['source_job']!=job or receipt['case']!=config['metadata']['case'] or receipt['licensed_payload_included'] or receipt['source_scheduler_state']!='COMPLETED':raise ValueError('Exact completed charged source required; retain failed evidence separately')
    archive=ROOT/receipt['local_file']
    if archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256'] or not receipt['transfer_SHA_and_length_verified']:raise ValueError('Closed archive transfer differs')
    prefix=f'campaigns/Level1_parent_charged_seed_GPU_v1/{receipt["case"]}/job_{job}/';checks=[];actual=[]
    with zipfile.ZipFile(archive) as z:
        if any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for n in z.namelist()):raise ValueError('Unexpected licensed/cache payload')
        state=json.loads(z.read(prefix+'status.json'));result=json.loads(z.read(prefix+'result.json'));provenance=json.loads(z.read(prefix+'provenance.json'))
        if state['Slurm_job']!=str(job) or state['package_manifest_sha256']!=submission['package_manifest_sha256'] or state['source']!=config['metadata'] or state['CPU_scientific_fallback'] or json.loads(z.read(prefix+'frozen_manifest.json'))!=config:raise ValueError('Actual charged execution identity differs')
        if z.read(prefix+'executed_driver.py')!=(package/'run_LiCl_charged_seed_static_GPU_v1.py').read_bytes() or provenance['source_parent_CONTCAR_sha256']!=source['source_actual_parent_CONTCAR_sha256'] or provenance['actual_PAW_metadata']!=config['PAW_metadata'] or provenance['seed_relaxed'] or provenance['parent_relaxation_repeated']:raise ValueError('Actual source/model/worker lineage differs')
        scheduler=z.read('source_scheduler_scontrol.txt').decode()
        for field in [f'JobId={job} ','JobName=sei_LiCl_charged_seed_GPU ','JobState=COMPLETED ','NodeList='+state['hostname']+' ']:
            if field not in scheduler:raise ValueError('Actual source allocation identity differs')
        if [v['spec'] for v in result['results']]!=config['records'] or receipt['closed_static_calls']!=3:raise ValueError('Exactly three unique static controls required')
        for saved,spec in zip(result['results'],config['records']):
            stage=prefix+spec['folder']+'/';meta=dict(config['metadata'],ENCUT_eV=spec['ENCUT_eV'],kmesh=spec['kmesh'])
            q=static_raw(stage_bytes(z,stage),package/spec['folder'],meta,config['actual_charged_XML_PAW_signature'])
            backend=json.loads(z.read(stage+'GPU_backend.json'))
            if backend['binary_sha256']!=config['required_GPU_binary_sha256'] or backend['Slurm_job_id']!=str(job) or backend['CPU_fallback_allowed'] or not backend['CUDA_VISIBLE_DEVICES']:raise ValueError('Actual Slurm GPU backend differs')
            xml=z.read(stage+'vasprun.xml');tree=ET.fromstring(xml)
            for name,value in [('IBRION',-1),('ISIF',2),('NSW',0),('ISYM',0),('ISMEAR',0),('NELM',160)]:
                if int(tree.find("parameters//i[@name='"+name+"']").text)!=value:raise ValueError('Actual XML static control differs: '+name)
            if tree.find("parameters//i[@name='LDAU']").text.strip().upper() not in ['F','FALSE','.FALSE.'] or float(tree.find("parameters//i[@name='SIGMA']").text)!=.05:raise ValueError('Actual Hubbard/smearing branch differs')
            for name,field in [('vasprun.xml','XML_sha256'),('OUTCAR','OUTCAR_sha256'),('POSCAR','POSCAR_sha256')]:
                if sha(z.read(stage+name))!=saved[field]:raise ValueError('Actual raw/report fingerprints differ')
            stress=np.array([[float(v) for v in row.text.split()] for row in tree.findall('calculation')[-1].findall("varray[@name='stress']/v")])*.1
            force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max())
            if abs(q['energy_eV']-saved['energy_eV'])>1e-10 or abs(force-saved['max_force_eV_A'])>1e-10 or not np.allclose(stress,saved['stress_GPa'],atol=1e-10,rtol=0) or not np.allclose(q['forces_eV_A'],saved['forces_eV_A'],atol=1e-10,rtol=0):raise ValueError('Actual static derivatives differ')
            actual.append(dict(energy_eV=q['energy_eV'],stress_GPa=stress.tolist(),forces_eV_A=q['forces_eV_A']))
            checks.append(dict(spec=spec,XML_sha256=q['XML_sha256'],OUTCAR_sha256=saved['OUTCAR_sha256'],POSCAR_sha256=saved['POSCAR_sha256'],energy_eV=q['energy_eV'],max_force_eV_A=force,stress_GPa=stress.tolist(),actual_charge_e=q['actual_charge_e'],actual_NELECT=q['actual_NELECT'],actual_XML_PAW_signature=q['actual_PAW_signature'],normal_GPU_termination_verified=True,all_SCF_steps_verified=True,derivative_energy_semantics_verified=True))
        controls={}
        for label,other in zip(['cut850','kfine6'],actual[1:]):
            check=static_difference(actual[0],other,53);change=float(abs(np.asarray(other['forces_eV_A'])-np.asarray(actual[0]['forces_eV_A'])).max())
            check.update(maximum_force_component_change_eV_A=change,force_component_change_limit_eV_A=config['force_component_change_limit_eV_A']);check['accepted']=bool(check['accepted'] and change<=config['force_component_change_limit_eV_A']);controls[label]=check
        passed=all(v['accepted'] for v in controls.values())
        if controls!=result['controls'] or passed!=result['charged_unrelaxed_seed_numerical_controls_passed']:raise ValueError('Independently recomputed charged precision gates differ')
        expected='charged_seed_static_controls_closed_requires_raw_audit' if passed else 'charged_seed_static_controls_require_numerical_review'
        if state['stage']!=expected:raise ValueError('Closed stage differs from actual numerical gates')
    return dict(source=source,source_job=job,source_archive_receipt=receipt,actual_three_static_outputs_raw_verified=True,charged_unrelaxed_seed_numerical_controls_passed=passed,controls=controls,raw_checks=checks,
        seed_relaxed=False,endpoint_admitted=False,NEB_ready=False,migration_barrier_eV=None,ionic_conductivity_S_cm=None,charged_size_converged=False,spin_state_verified=False,thermodynamic_defect_population_verified=False,multiobjective_ranking_admitted=False,
        analyzer_sha256=sha(Path(__file__).read_bytes()),static_raw_helper_sha256=sha((ROOT/'scripts/audit_LiF_symmetry_generator_outputs.py').read_bytes()),checked_utc=datetime.now(timezone.utc).isoformat())

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--receipt',type=Path);p.add_argument('--source-only',action='store_true');p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    if args.source_only==bool(args.receipt):raise ValueError('Choose source-only or a real closed archive receipt')
    if args.output.exists():raise ValueError('Do not overwrite independent raw audits')
    if args.source_only:
        package,config,submission,parent,source=preflight();report=dict(source=source,source_job=parent['source_job'],source_only=True,charged_outputs_verified=0,endpoint_admitted=False,barrier_or_conductivity_admitted=False,analyzer_sha256=sha(Path(__file__).read_bytes()))
    else:report=audit(args.receipt.resolve())
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');args.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(args.output),source_only=args.source_only,charged_outputs_verified=report.get('charged_outputs_verified',3))))
