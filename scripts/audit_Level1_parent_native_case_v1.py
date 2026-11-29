"""Independent native-elastic raw audit; displaced XML is never the parent geometry."""
from pathlib import Path
from datetime import datetime, timezone
import argparse, hashlib, json, re, sys, tempfile, zipfile
import xml.etree.ElementTree as ET
import numpy as np
from pymatgen.io.vasp import Incar
from audit_closed_level1_GPU_case_v1 import audit_case
from native_elastic_contract import read_native_tensor, assess_tensor, native_workflow_from_incar_text
from neb_raw_identity_contract import require_same_paw, require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result
from gamma_mesh_contract import unshifted_gamma_mesh

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
REMOTE_ROOT = '<HPC_ROOT>/sei_inverse_design/'

def sha(payload): return hashlib.sha256(payload).hexdigest()

def json_equal(a, b):
    return json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)


def tensor_controls_equal(actual, recorded):
    """Allow host norm roundoff only; all QA decisions and limits stay exact."""
    if set(actual) != set(recorded):
        return False
    for name in actual:
        a, b = dict(actual[name]), dict(recorded[name])
        x, y = a.pop('relative_tensor_difference'), b.pop('relative_tensor_difference')
        if not np.isclose(x, y, rtol=1e-12, atol=1e-15) or not json_equal(a, b):
            return False
    return True

def member_path(absolute):
    if not absolute.startswith(REMOTE_ROOT): raise ValueError('Evidence path leaves project')
    relative = absolute[len(REMOTE_ROOT):]
    if not relative or '..' in Path(relative).parts: raise ValueError('Unsafe evidence path')
    return relative

def parent_preflight():
    package = ROOT / 'deployment/LiCl_Level2_native_GPU_v1'
    config = json.loads((package / 'manifest.json').read_bytes())
    for name, digest in config['files'].items():
        if sha((package / name).read_bytes()) != digest: raise ValueError('Frozen native package changed')
    meta = config['metadata']
    source_path = ROOT / meta['source_Level1_raw_audit']
    if sha(source_path.read_bytes()) != meta['source_Level1_raw_audit_sha256']: raise ValueError('Source audit changed')
    source = json.loads(source_path.read_bytes())
    if sha(source_path.with_suffix('.executed_analyzer.py').read_bytes()) != source['analyzer_sha256']:
        raise ValueError('Original executed parent auditor changed')
    receipt = source_path.parent / 'collection_receipt.json'
    actual = audit_case(ROOT, receipt)
    # The original timestamp and auditor identity describe the prior execution.
    for key in set(actual) | set(source):
        if key not in {'checked_utc','analyzer_sha256'} and not json_equal(actual[key],source[key]):
            raise ValueError('Recomputed actual source audit differs: '+key)
    if not actual['raw_level1_parent_and_controls_audit_passed']: raise ValueError('Unaccepted parent')
    if actual['actual_relaxed_parent_CONTCAR_sha256'] != meta['parent_CONTCAR_sha256'] or actual['actual_final_static_XML_sha256'] != meta['source_final_static_XML_sha256']:
        raise ValueError('Source parent or final static identity differs')
    source_receipt = actual['source_archive_receipt']
    with zipfile.ZipFile(ROOT / source_receipt['local_file']) as z:
        parent = z.read(actual['actual_relaxed_parent_CONTCAR_member'])
        relaxation_xml = z.read(meta['source_work'] + '/relax2/vasprun.xml')
        if sha(relaxation_xml) != meta['parent_relaxation_XML_sha256']: raise ValueError('Relaxation XML differs')
    for spec in config['records']:
        if (package / spec['folder'] / 'POSCAR').read_bytes() != parent: raise ValueError('Native input does not use actual source CONTCAR bytes')
    return package, config, actual, parent

def raw_native(z, prefix, expected_inputs, signature, nelect, binary, source_job=None):
    """Re-read actual native Hamiltonian, all SCFs, PAW, GPU runtime and tensor."""
    with tempfile.TemporaryDirectory() as tmp:
        leaf = Path(tmp)
        for name in ['INCAR', 'KPOINTS', 'POSCAR', 'vasprun.xml', 'OUTCAR']:
            (leaf / name).write_bytes(z.read(prefix + name))
        for name, payload in expected_inputs.items():
            if (leaf / name).read_bytes() != payload: raise ValueError('Native actual input differs: ' + name)
        xml = (leaf / 'vasprun.xml').read_bytes()
        require_same_paw(xml, signature)
        require_normal_gpu_termination((leaf / 'OUTCAR').read_bytes(), z.read(prefix + 'vasp.stdout'))
        tree = ET.fromstring(xml)
        inc = Incar.from_file(leaf / 'INCAR')
        if native_workflow_from_incar_text((leaf / 'INCAR').read_text()) != dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE'):
            raise ValueError('Native workflow differs')
        def parameter(key):
            node = tree.find("parameters//i[@name='" + key + "']")
            if node is None: raise ValueError('Missing actual XML parameter ' + key)
            return node.text.strip()
        for key in ['IBRION','ISIF','NFREE','ISPIN','ISMEAR','NELM','ISYM']:
            if int(parameter(key)) != int(inc[key]): raise ValueError('Actual native XML/input differs: ' + key)
        if inc['NSW'] != 1 or inc['ISPIN'] != 1: raise ValueError('Native nonspin branch differs')
        for key, xml_key in [('ENCUT','ENMAX'),('POTIM','POTIM'),('EDIFF','EDIFF'),('SIGMA','SIGMA')]:
            if abs(float(parameter(xml_key)) - float(inc[key])) > 1e-12: raise ValueError('Actual XML precision differs: ' + key)
        if parameter('GGA').upper() != 'PE': raise ValueError('Actual GGA differs')
        for key in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']:
            if parameter(key).upper() not in ['F','FALSE','.FALSE.']: raise ValueError('Actual Hamiltonian differs: ' + key)
        mesh = unshifted_gamma_mesh((leaf / 'KPOINTS').read_text())
        if list(map(int, tree.find("kpoints/generation/v[@name='divisions']").text.split())) != mesh:
            raise ValueError('Actual XML mesh differs')
        iterations = [len(c.findall('scstep')) for c in tree.findall('calculation')]
        if not iterations or any(n <= 0 or n >= int(parameter('NELM')) for n in iterations): raise ValueError('Incomplete or unclosed native SCF')
        # VASP native finite differences expand the input NSW=1 internally:
        # retained actual calibrations on all three main GPU hosts report 73.
        # Preserve that value; it is not a changed user ionic-relaxation limit.
        if int(parameter('NSW')) < len(iterations): raise ValueError('Invalid actual native displacement capacity')
        q = charge_and_result(leaf)
        if q['charge_e'] != 0 or q['NELECT'] != nelect or len(q['forces_eV_A']) != sum(s['atomspertype'] for s in signature):
            raise ValueError('Actual native quantum composition differs')
        if not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['stress_VASP_kbar']).all() or not np.isfinite(q['energy_eV']):
            raise ValueError('Non-finite native derivatives')
        if source_job is not None:
            backend = json.loads(z.read(prefix + 'GPU_backend.json'))
            if backend['binary_sha256'] != binary or backend['Slurm_job_id'] != str(source_job) or backend['CPU_fallback_allowed'] or not backend['CUDA_VISIBLE_DEVICES']:
                raise ValueError('Actual Slurm GPU backend differs')
        tensor = read_native_tensor(leaf / 'OUTCAR')
        imaginary = [float(v) for v in re.findall(r'f/i=\s*([\d.]+)\s*THz', (leaf / 'OUTCAR').read_text(errors='replace'))]
        return tensor, dict(XML_sha256=sha(xml), OUTCAR_sha256=sha((leaf/'OUTCAR').read_bytes()),
            POSCAR_sha256=sha((leaf/'POSCAR').read_bytes()), ENCUT_eV=inc['ENCUT'], kmesh=mesh,
            POTIM=inc['POTIM'], native_calculations=len(iterations), maximum_SCF_iterations=max(iterations),
            input_NSW=inc['NSW'],actual_XML_NSW=int(parameter('NSW')),
            actual_NELECT=q['NELECT'], actual_charge_e=q['charge_e'], normal_GPU_termination_verified=True,
            all_SCF_steps_verified=True, actual_XML_PAW_signature=signature, gamma_imaginary_frequencies_THz=imaginary)

def calibration_audit(z, prefix, state, binary):
    cert = json.loads(z.read(prefix + 'native_certificate_snapshot.json'))
    if not cert['accepted'] or cert['hostname'] != state['hostname'] or cert['binary_sha256'] != binary or cert['workflow'] != dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE'):
        raise ValueError('Captured certificate identity differs')
    report_member = member_path(cert['calibration_report_file'])
    payload = z.read(report_member)
    if sha(payload) != cert['calibration_report_sha256']: raise ValueError('Captured calibration report differs')
    report = json.loads(payload)
    package_prefix = 'deployment/native_GPU_elastic_qualification_v1/'
    config_bytes = z.read(package_prefix + 'manifest.json'); config = json.loads(config_bytes)
    if report['package_manifest_sha256'] != sha(config_bytes) or not report['native_elastic_workflow_accepted']:
        raise ValueError('Original calibration package or acceptance differs')
    if config_bytes != (ROOT / package_prefix / 'manifest.json').read_bytes(): raise ValueError('Unknown calibration source package')
    for name, digest in config['files'].items():
        if sha(z.read(package_prefix + name)) != digest: raise ValueError('Calibration frozen file differs')
    source = config['records'][0]
    reference_bytes = z.read(package_prefix + 'Li2S/reference_CPU_OUTCAR')
    if sha(reference_bytes) != source['source_CPU_OUTCAR_sha256']: raise ValueError('Historical reference tensor raw differs')
    signature = [dict(atomspertype=2,element='Li',valence=3.0,pseudopotential='PAW_PBE Li_sv 10Sep2004'),
                 dict(atomspertype=1,element='S',valence=6.0,pseudopotential='PAW_PBE S 06Sep2000')]
    if len(report['results']) != 1: raise ValueError('Unexpected calibration records')
    row = report['results'][0]
    native_prefix = member_path(row['native_quantum_output_dir']) + '/'
    inputs = {n:z.read(package_prefix+'Li2S/'+n) for n in ['POSCAR','INCAR','KPOINTS']}
    tensor, evidence = raw_native(z, native_prefix, inputs, signature, 12, binary)
    if evidence['XML_sha256'] != row['XML_sha256'] or evidence['OUTCAR_sha256'] != row['native_OUTCAR_sha256'] or not np.allclose(tensor,row['Cij_GPa'],atol=1e-8,rtol=0):
        raise ValueError('Calibration raw/report binding differs')
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/'OUTCAR'; path.write_bytes(reference_bytes)
        comparison = assess_tensor(read_native_tensor(path),tensor,config['native_tensor_relative_limit'],config['native_tensor_maximum_absolute_limit_GPa'])
    if not comparison['accepted'] or not json_equal(comparison,row['native_tensor_comparison']) or not row['actual_GPU_execution_observed']:
        raise ValueError('Independently reconstructed calibration comparison failed')
    gpu_bytes = z.read(str(Path(report_member).parent / 'GPU_use.json').replace('\\','/'))
    observed = False
    for sample in json.loads(gpu_bytes):
        for match in sample.get('matching_actual_binary_processes',[]):
            fields = [v.strip() for v in match['gpu'].split(',')]
            observed |= len(fields)==3 and fields[0].startswith('GPU-') and float(fields[1])>0 and float(fields[2])>256
    if not observed: raise ValueError('Calibration GPU execution samples absent')
    return dict(hostname=cert['hostname'],binary_sha256=binary,source_job=cert['source_job'],
        certificate_sha256=sha(z.read(prefix+'native_certificate_snapshot.json')),
        report_sha256=sha(payload),GPU_samples_sha256=sha(gpu_bytes),comparison=comparison,raw_evidence=evidence)

def audit(receipt_path):
    package, config, parent_audit, parent = parent_preflight()
    receipt = json.loads(receipt_path.read_bytes()); job = receipt['source_job']
    if not isinstance(job,int) or job<1 or receipt['case'] != config['metadata']['case']: raise ValueError('Wrong native source')
    archive = ROOT / receipt['local_file']
    if archive.stat().st_size != receipt['bytes'] or sha(archive.read_bytes()) != receipt['sha256'] or not receipt['transfer_SHA_and_length_verified'] or receipt['licensed_payload_included']:
        raise ValueError('Native archive transfer differs')
    if receipt['source_scheduler_state'] != 'COMPLETED': raise ValueError('Preserve failed output for review; do not admit')
    prefix = f'campaigns/Level1_parent_native_elastic_GPU_v1/{receipt["case"]}/job_{job}/'
    with zipfile.ZipFile(archive) as z:
        if any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for n in z.namelist()): raise ValueError('Unexpected licensed/cache payload')
        state=json.loads(z.read(prefix+'status.json')); result=json.loads(z.read(prefix+'result.json'))
        manifest=z.read('deployment/LiCl_Level2_native_GPU_v1/manifest.json')
        if manifest != (package/'manifest.json').read_bytes() or json.loads(z.read(prefix+'frozen_manifest.json')) != config or state['package_manifest_sha256'] != sha(manifest):
            raise ValueError('Actual frozen native package differs')
        if state['Slurm_job'] != str(job) or state['source'] != config['metadata'] or state['CPU_scientific_fallback']:
            raise ValueError('Actual execution identity differs')
        scheduler=z.read('source_scheduler_scontrol.txt').decode()
        for field in [f'JobId={job} ', 'JobName=sei_LiCl_native_L2_GPU ', 'JobState=COMPLETED ', 'NodeList='+state['hostname']+' ']:
            if field not in scheduler: raise ValueError('Actual source scheduler identity differs: '+field)
        if z.read(prefix+'executed_driver.py') != (package/'run_Level1_parent_native_elastic_GPU_v1.py').read_bytes(): raise ValueError('Actual driver differs')
        provenance=json.loads(z.read(prefix+'provenance.json'))
        meta=config['metadata']
        if provenance['source_parent_CONTCAR_sha256'] != sha(parent) or provenance['source_Level1_raw_audit_sha256'] != meta['source_Level1_raw_audit_sha256'] or provenance['actual_PAW_metadata'] != config['PAW_metadata'] or provenance['parent_reoptimized']:
            raise ValueError('Actual parent/PAW lineage differs')
        calibration=calibration_audit(z,prefix,state,config['required_GPU_binary_sha256'])
        if calibration['certificate_sha256'] != provenance['native_certificate_sha256']: raise ValueError('Actual certificate snapshot differs')
        rows=result['results']
        if [r['spec'] for r in rows] != config['records'] or receipt['closed_native_records'] != 4: raise ValueError('Complete unique native records required')
        tensors={}; evidence=[]
        for row,spec in zip(rows,config['records']):
            label=spec['label']; inputs={n:(package/spec['folder']/n).read_bytes() for n in ['POSCAR','INCAR','KPOINTS']}
            tensor,check=raw_native(z,prefix+label+'/',inputs,parent_audit['actual_PAW_signature'],meta['NELECT'],config['required_GPU_binary_sha256'],job)
            for key in ['XML_sha256','OUTCAR_sha256','POSCAR_sha256']:
                if check[key]!=row[key]: raise ValueError('Native raw/report binding differs: '+key)
            if check['ENCUT_eV']!=spec['ENCUT_eV'] or check['kmesh']!=spec['kmesh'] or check['POTIM']!=spec['POTIM'] or not np.allclose(tensor,row['Cij_GPa'],atol=1e-8,rtol=0): raise ValueError('Native spec/tensor differs')
            tensors[label]=tensor; evidence.append(dict(label=label,**check))
        ref=tensors['base0075']; limit=config['relative_tensor_difference_limit']
        controls=dict(displacement_halving=assess_tensor(tensors['base015'],ref,limit,denominator='result'),
            cutoff=assess_tensor(ref,tensors['cut850'],limit,denominator='reference'),kpoint=assess_tensor(ref,tensors['kfine17'],limit,denominator='reference'))
        accepted=all(c['accepted'] for c in controls.values())
        if not tensor_controls_equal(controls,result['controls']) or accepted != result['numerical_elastic_QA_passed'] or not np.allclose(ref,result['Cij_GPa'],atol=1e-8,rtol=0): raise ValueError('Recomputed tensor QA differs')
        expected_stage='native_elastic_complete_requires_raw_audit' if accepted else 'native_elastic_numerical_or_Born_review_required'
        if state['stage']!=expected_stage: raise ValueError('Closed status differs from actual QA')
        from sei import vrh
        properties=vrh((ref+ref.T)/2) if accepted else None
        if not json_equal(properties,result['properties']): raise ValueError('Recomputed VRH differs')
        if result['parent_reoptimized'] or not result['requires_independent_raw_audit'] or result['multiobjective_ranking_admitted']:
            raise ValueError('Unexpected scientific admission scope')
    return dict(case=receipt['case'],source_job=job,raw_native_outputs_verified=True,numerical_elastic_QA_passed=accepted,
        source_archive_receipt=receipt,source_parent_CONTCAR_sha256=sha(parent),source_parent_audit_sha256=meta['source_Level1_raw_audit_sha256'],
        reference_geometry='Actual undisplaced Level1 relax2 CONTCAR; native final displaced XML is not the parent',
        Cij_GPa=ref.tolist(),properties=properties,controls=controls,raw_evidence=evidence,native_calibration=calibration,
        gamma_soft_mode_flag=any(f>.6 for r in evidence for f in r['gamma_imaginary_frequencies_THz']),
        full_phonon_stability_verified=False,fracture_toughness=None,B_over_G_is_fracture_toughness=False,
        ionic_conductivity_S_cm=None,multiobjective_ranking_admitted=False,checked_utc=datetime.now(timezone.utc).isoformat(),
        analyzer_sha256=sha(Path(__file__).read_bytes()))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--receipt',type=Path);p.add_argument('--source-only',action='store_true');p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    if args.source_only == bool(args.receipt): raise ValueError('Choose source-only or an actual native archive receipt')
    if args.output.exists(): raise ValueError('Do not overwrite scientific audits')
    if args.source_only:
        package,config,source,parent=parent_preflight()
        report=dict(source_parent_raw_reaudited=True,source_job=source['source_job'],actual_parent_CONTCAR_sha256=sha(parent),
            native_prepared_inputs_bound_to_actual_parent=True,native_outputs_verified=0,native_elastic_properties_admitted=False,
            source_only=True,package_manifest_sha256=sha((package/'manifest.json').read_bytes()),analyzer_sha256=sha(Path(__file__).read_bytes()))
    else: report=audit(args.receipt.resolve())
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    args.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(args.output),source_only=args.source_only,native_outputs_verified=report.get('native_outputs_verified',4))))
