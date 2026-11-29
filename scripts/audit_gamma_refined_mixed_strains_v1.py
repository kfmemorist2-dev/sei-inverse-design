"""Audit 12 tightened normal strains plus the original 12 verified shear strains."""
from pathlib import Path
from datetime import datetime, timezone
import argparse, hashlib, importlib.util, json, re, tempfile, zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from audit_gamma_all_closed_strains_v1 import audit as audit_original, independent_fit
from neb_raw_identity_contract import require_same_paw, require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result
from gamma_mesh_contract import unshifted_gamma_mesh
from vasp_runtime_precision_contract import require_actual_ediff

ROOT=Path(__file__).resolve().parents[1]
CASE='gamma_normal_force_refinement_GPU_v1'
NORMAL=[0,1,2,3,4,5,12,13,14,15,16,17]
SHEAR=[6,7,8,9,10,11,18,19,20,21,22,23]

def sha(data):return hashlib.sha256(data).hexdigest()

def source_preflight():
    package=ROOT/'deployment'/CASE;payload=(package/'manifest.json').read_bytes();config=json.loads(payload)
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen refinement package differs: '+name)
    receipt=json.loads((ROOT/'results/gamma_normal_force_refinement_GPU_submission.json').read_bytes())
    if sha(payload)!=receipt['package_manifest_sha256']:raise ValueError('Submitted refinement package differs')
    original_path=ROOT/receipt['source_all24_raw_audit'];original=json.loads(original_path.read_bytes())
    if sha(original_path.read_bytes())!=config['source_raw_audit_sha256'] or (package/'source_all24_raw_audit.json').read_bytes()!=original_path.read_bytes():
        raise ValueError('Frozen original full raw audit differs')
    if sha(original_path.with_suffix('.executed_analyzer.py').read_bytes())!=original['analyzer_sha256']:
        raise ValueError('Original executed auditor identity differs')
    checked=audit_original(ROOT/original['source_report'])
    for key in ['case','source_report_sha256','package_manifest_sha256','points_raw_verified','missing_points',
                'parent_raw_audit','raw_evidence','tensor','full_24_points_verified','elastic_properties_admitted']:
        if checked[key]!=original[key]:raise ValueError('Original complete raw audit cannot be reconstructed: '+key)
    old=ROOT/'deployment/gamma_phosphate_finite_strain_GPU_v1';base=json.loads((old/'manifest.json').read_bytes())
    if config['normal_refinement_indices']!=NORMAL or config['reused_original_shear_indices']!=SHEAR or config['force_limit_eV_A']!=.0001:
        raise ValueError('Refinement coverage/force limit changed')
    for key in ['baseline_CONTCAR_sha256','required_binary_sha256','ENCUT_eV','kmesh','tensor_relative_range_limit','tensor_asymmetry_limit_GPa','B_G_range_limit']:
        if config[key]!=base[key]:raise ValueError('Refinement changed source Hamiltonian/physical QA: '+key)
    inc=Incar.from_file(package/'INCAR');expected=Incar.from_file(old/'INCAR');expected.update(EDIFF=1e-9,EDIFFG=-.0001,NSW=400)
    if dict(inc)!=dict(expected) or (package/'KPOINTS').read_bytes()!=(old/'KPOINTS').read_bytes() or (package/'parent_POSCAR').read_bytes()!=(old/'parent_POSCAR').read_bytes():
        raise ValueError('Unexpected refinement input changes')
    proofs={v['index']:v for v in checked['raw_evidence']}
    for point,prior in zip(config['points'],base['points']):
        index=point['index']
        for key in ['index','magnitude','component','sign','Green_Lagrange_strain','deformation_gradient']:
            if point[key]!=prior[key]:raise ValueError('Refined strain definition differs')
        if index in NORMAL:
            proof=proofs[index];work=f'campaigns/gamma_phosphate_finite_strain_GPU_v1/point_{index:02d}/job_{proof["source_job"]}'
            if point['source_closed_work']!=work or point['source_XML_sha256']!=proof['XML_sha256'] or point['source_CONTCAR_sha256']!=proof['CONTCAR_sha256']:
                raise ValueError('Refined seed source identity differs')
            with zipfile.ZipFile(ROOT/proof['archive']) as z:seed=z.read(work+'/relax/CONTCAR')
            if seed!=(package/point['POSCAR_file']).read_bytes():raise ValueError('Refinement seed is not actual original closed geometry')
    return package,config,base,original,receipt

def audit_point(receipt_path,package,config,submission):
    r=json.loads(receipt_path.read_bytes());index=r['index'];job=r['source_job']
    if r['case']!=CASE or index not in NORMAL or r['source_array_job']!=submission['Slurm_array_job'] or r['source_alias']!=f'{submission["Slurm_array_job"]}_{index}':
        raise ValueError('Refined point source identity differs')
    if r['source_scheduler_state']!='COMPLETED' or not r['transfer_SHA_and_length_verified'] or r['licensed_payload_included']:
        raise ValueError('Refined source is not a transferred successful terminal case')
    archive=ROOT/r['local_file'];manifest=(package/'manifest.json').read_bytes();prefix=f'campaigns/{CASE}/point_{index:02d}/job_{job}/'
    if archive.stat().st_size!=r['bytes'] or sha(archive.read_bytes())!=r['sha256'] or r['package_manifest_sha256']!=sha(manifest) or r['source_work']!=prefix.rstrip('/'):
        raise ValueError('Refined archive length/SHA/path/package differs')
    point=config['points'][index]
    with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as tmp:
        if len(z.namelist())!=r['files'] or len(set(z.namelist()))!=r['files'] or any(Path(n).name in {'POTCAR','CHG','CHGCAR','WAVECAR','WAVEDER'} or '..' in Path(n).parts or n.startswith('/') for n in z.namelist()):
            raise ValueError('Unexpected public archive members')
        if z.read('frozen_manifest.json')!=manifest or z.read(prefix+'executed_driver.py')!=(package/'run_gamma_normal_force_refinement_GPU_v1.py').read_bytes():
            raise ValueError('Actual frozen execution differs')
        scheduler=z.read('source_scheduler_scontrol.txt').decode()
        for key,value in [('JobId',job),('ArrayJobId',submission['Slurm_array_job']),('ArrayTaskId',index),('JobState','COMPLETED')]:
            if not re.search(r'(?:^|\s)'+key+'='+str(value)+r'(?:\s|$)',scheduler):raise ValueError('Actual scheduler source differs')
        state=json.loads(z.read(prefix+'status.json'));provenance=json.loads(z.read(prefix+'provenance.json'));saved=json.loads(z.read(prefix+'point_result.json'))
        backend=json.loads(z.read(prefix+'relax/GPU_backend.json'))
        if state['stage']!='strain_point_complete' or state['point']!=index or state['Slurm_job']!=str(job) or state['CPU_fallback_allowed']:
            raise ValueError('Actual closed state differs')
        if provenance['point']!=point or provenance['package_manifest_sha256']!=sha(manifest) or provenance['binary_sha256']!=config['required_binary_sha256'] or provenance['hostname']!=state['hostname']:
            raise ValueError('Actual refinement provenance differs')
        if not re.search(r'(?:^|\s)NodeList='+re.escape(state['hostname'])+r'(?:\s|$)',scheduler):raise ValueError('Actual scheduler host differs')
        if backend['binary_sha256']!=config['required_binary_sha256'] or backend['Slurm_job_id']!=str(job) or backend['CPU_fallback_allowed'] or not backend['CUDA_VISIBLE_DEVICES']:
            raise ValueError('Actual approved Slurm GPU backend differs')
        leaf=Path(tmp)
        for name in ['POSCAR','INCAR','KPOINTS','CONTCAR','vasprun.xml']:(leaf/name).write_bytes(z.read(prefix+'relax/'+name))
        for name,source in [('POSCAR',point['POSCAR_file']),('INCAR','INCAR'),('KPOINTS','KPOINTS')]:
            if (leaf/name).read_bytes()!=(package/source).read_bytes():raise ValueError('Actual frozen refined input differs: '+name)
        xml=(leaf/'vasprun.xml').read_bytes();cont=(leaf/'CONTCAR').read_bytes()
        if sha(xml)!=saved['XML_sha256'] or sha(cont)!=saved['CONTCAR_sha256'] or saved['index']!=index or not saved['point_force_accepted'] or saved['package_manifest_sha256']!=sha(manifest):
            raise ValueError('Refined raw/result binding differs')
        signature=[dict(atomspertype=n,element=e,valence=v,pseudopotential=p['titel']) for n,e,v,p in zip([12,4,16],['Li','P','O'],[3.,5.,6.],config['expected_PAW_metadata'])]
        require_same_paw(xml,signature);require_normal_gpu_termination(z.read(prefix+'relax/OUTCAR'),z.read(prefix+'relax/vasp.stdout'))
        q=charge_and_result(leaf);tree=ET.fromstring(xml)
        def parameter(k):
            item=tree.find("parameters//i[@name='"+k+"']")
            if item is None:raise ValueError('Missing actual XML parameter '+k)
            return item.text.strip()
        inc=Incar.from_file(package/'INCAR')
        for key in ['IBRION','ISIF','ISPIN','ISYM','NSW','NELM']:
            if int(parameter(key))!=inc[key]:raise ValueError('Actual refined branch differs: '+key)
        for key,value in [('ENMAX',1050),('EDIFFG',-.0001),('POTIM',.2)]:
            if float(parameter(key))!=value:raise ValueError('Actual refined precision differs: '+key)
        precision=require_actual_ediff(z.read(prefix+'relax/OUTCAR'),1e-9,parameter('EDIFF'))
        if parameter('GGA').upper()!='PE' or unshifted_gamma_mesh((leaf/'KPOINTS').read_text())!=[8,7,4] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=[8,7,4]:raise ValueError('Actual cut/k/PBE differs')
        for key in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']:
            if parameter(key).upper() not in ['F','FALSE','.FALSE.']:raise ValueError('Actual Hamiltonian differs')
        iterations=[len(c.findall('scstep')) for c in tree.findall('calculation')]
        if not iterations or any(n<=0 or n>=160 for n in iterations):raise ValueError('Unclosed refined SCF')
        if q['charge_e']!=0 or q['NELECT']!=152 or len(q['forces_eV_A'])!=32 or saved['charge_e']!=0 or saved['NELECT']!=152:raise ValueError('Actual neutral refined model differs')
        initial=read(leaf/'POSCAR',format='vasp');actual=read(leaf/'vasprun.xml',format='vasp-xml');final=read(leaf/'CONTCAR',format='vasp')
        parent=read(package/'parent_POSCAR',format='vasp');f=np.asarray(point['deformation_gradient'])
        if initial.get_chemical_symbols()!=parent.get_chemical_symbols() or not np.allclose(initial.cell.array,parent.cell.array@f.T,atol=1e-8,rtol=0):raise ValueError('Refined seed prescribed strain differs')
        for atoms in [actual,final]:
            if atoms.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Fixed strain changed during relaxation')
        _,distance=find_mic(final.positions-actual.positions,actual.cell,pbc=True)
        if max(distance)>1e-6:raise ValueError('Refined final XML/CONTCAR geometry differs')
        force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());sigma=-np.asarray(q['stress_VASP_kbar'])*.1
        if not np.isfinite(sigma).all() or not np.isfinite(force) or force>.0001 or force!=saved['max_force_eV_A'] or sigma.tolist()!=saved['Cauchy_tensile_GPa'] or saved['deformation_gradient']!=point['deformation_gradient'] or abs(q['energy_eV']-saved['energy_eV'])>1e-7:
            raise ValueError('Actual refined derivatives/strict force gate differ')
        row=dict(index=index,deformation_gradient=f.tolist(),Cauchy_tensile_GPa=sigma.tolist(),max_force_eV_A=force)
        proof=dict(index=index,source_job=job,source_alias=r['source_alias'],archive=r['local_file'],archive_sha256=r['sha256'],
                   XML_sha256=sha(xml),CONTCAR_sha256=sha(cont),PAW_sha256=provenance['PAW_sha256'],
                   max_force_eV_A=force,force_limit_eV_A=.0001,all_ionic_SCF_steps_verified=True,
                   normal_GPU_termination_verified=True,actual_closed_strained_seed_sha256=sha((leaf/'POSCAR').read_bytes()))
        proof['runtime_EDIFF_evidence']=precision
    return row,proof

def audit(source_only=False,allow_incomplete=False):
    package,config,base,original,submission=source_preflight()
    report=dict(case=CASE,package_manifest_sha256=sha((package/'manifest.json').read_bytes()),source_only=source_only,
                original_full24_raw_reaudited=True,refined_seed_lineages_raw_verified=12,source_audit_sha256=config['source_raw_audit_sha256'],
                original_shear_indices=SHEAR,normal_force_limit_eV_A=.0001,shear_force_limit_eV_A=.005,
                tensor=None,elastic_properties_admitted=False,multiobjective_ranking_admitted=False,
                full_phonon_stability_verified=False,fracture_toughness=None,ionic_conductivity_S_cm=None)
    rows=[];proofs=[]
    if not source_only:
        for path in sorted((ROOT/'results/gamma_refined_point_raw_evidence').glob('*/collection_receipt.json')):
            row,proof=audit_point(path,package,config,submission);rows.append(row);proofs.append(proof)
    if len({v['index'] for v in rows})!=len(rows):raise ValueError('Duplicate refined point attempts require explicit selection')
    missing=sorted(set(NORMAL)-{v['index'] for v in rows});report.update(refined_points_raw_verified=len(rows),missing_refined_indices=missing,refined_raw_evidence=proofs)
    if missing and not source_only and not allow_incomplete:raise ValueError('All 12 actual refined normals required; incomplete mode forbids tensor fitting')
    if not missing:
        source_report=json.loads((ROOT/original['source_report']).read_bytes())
        shear=[v for v in source_report['actual_raw_samples'] if v['index'] in SHEAR]
        combined=sorted(rows+shear,key=lambda v:v['index'])
        if len(combined)!=24 or {v['index'] for v in combined}!=set(range(24)):raise ValueError('Exactly 24 unique mixed-source derivatives required')
        old_paw={v['PAW_sha256'] for v in source_report['raw_provenance']}
        if len(old_paw)!=1 or {v['PAW_sha256'] for v in proofs}!=old_paw:raise ValueError('Refined/original PAW bytes differ')
        spec=importlib.util.spec_from_file_location('frozen_mixed_gamma_contract',package/'finite_strain_DFT_contract.py');contract=importlib.util.module_from_spec(spec);spec.loader.exec_module(contract)
        tensor=contract.fit(combined,base['force_limit_eV_A'],base['tensor_relative_range_limit'],base['tensor_asymmetry_limit_GPa'],base['B_G_range_limit'])
        fits=independent_fit(combined,config['points'])
        if not np.allclose(fits['full'],tensor['C_raw_GPa'],atol=1e-8,rtol=0) or not np.allclose(fits['half'],tensor['C_half_range_raw_GPa'],atol=1e-8,rtol=0):raise ValueError('Independent full-rank work-conjugate fit differs')
        report.update(tensor=tensor,actual_raw_samples=combined,elastic_properties_admitted=tensor['accepted'],
                      original_shear_raw_evidence=[v for v in original['raw_evidence'] if v['index'] in SHEAR],
                      normal_strict_force_gate_independently_verified=True,independent_full_rank_fit_verified=True)
    report.update(analyzer_sha256=sha(Path(__file__).read_bytes()),runtime_precision_contract_sha256=sha((ROOT/'scripts/vasp_runtime_precision_contract.py').read_bytes()),checked_utc=datetime.now(timezone.utc).isoformat())
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source-only',action='store_true');p.add_argument('--allow-incomplete',action='store_true');p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    if args.output.exists():raise ValueError('Do not overwrite prior evidence')
    result=audit(args.source_only,args.allow_incomplete);args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    args.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(source_only=args.source_only,refined_points=result['refined_points_raw_verified'],elastic_properties_admitted=result['elastic_properties_admitted'])))
