"""Reaudit every retained gamma strain; require all 24 for any tensor fit."""
from pathlib import Path
from collections import Counter
from datetime import datetime,timezone
import argparse,ast,hashlib,importlib.util,io,json,re,sys,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result
from gamma_mesh_contract import unshifted_gamma_mesh
ROOT=Path(__file__).resolve().parents[1]
CASE='gamma_phosphate_finite_strain_GPU_v1'
sys.path.insert(0,str(ROOT))

def sha(data):return hashlib.sha256(data).hexdigest()

def candidates():
    result=[]
    for p in sorted((ROOT/'results/interim_closed_strain_audits'/CASE).rglob('*collection_receipt*.json')):
        payload=json.loads(p.read_bytes())
        for v in payload if isinstance(payload,list) else [payload]:
            if v.get('case')!=CASE:continue
            local=v.get('local_file',v.get('local_archive'))
            if not local:continue
            if v['licensed_payload_included']:raise ValueError('Unexpected archived payload')
            result.append(dict(index=v['index'],job=v['source_job'],archive=ROOT/local,bytes=v['bytes'],sha256=v['sha256'],receipt=p.relative_to(ROOT).as_posix()))
    manifest=ROOT/'results/server_bundles/manifest_20261106T034130Z.json'
    for v in json.loads(manifest.read_bytes())['archives']:
        if v.get('campaign')!=CASE or v.get('kind')!='independent_DFT_finite_strain_point':continue
        m=re.search(r'_point_([0-9]+)_job_([0-9]+)_',v['file'])
        if m is None:raise ValueError('Legacy source identity absent')
        result.append(dict(index=int(m[1]),job=int(m[2]),archive=ROOT/'results/server_bundles'/v['file'],bytes=v['bytes'],sha256=v['sha256'],receipt=manifest.relative_to(ROOT).as_posix()))
    return result

def verified_zip(entry):
    path=entry['archive']
    if path.stat().st_size!=entry['bytes'] or sha(path.read_bytes())!=entry['sha256']:raise ValueError('Retained raw archive length/SHA differs')
    return zipfile.ZipFile(path)

def independent_fit(rows,points):
    """Solve intercept plus engineering-strain slopes using explicit stress pullback."""
    if len(rows)!=24 or {r['index'] for r in rows}!=set(range(24)) or len(points)!=24 or {p['index'] for p in points}!=set(range(24)):
        raise ValueError('Independent fit also requires exactly 24 unique points')
    specifications={p['index']:p for p in points};fits={}
    for half in [False,True]:
        design=[];observed=[]
        for row in rows:
            spec=specifications[row['index']]
            if half and spec['magnitude']!=.005:continue
            f=np.asarray(row['deformation_gradient']);e=.5*(f.T@f-np.eye(3));inv=np.linalg.inv(f)
            s=np.linalg.det(f)*inv@np.asarray(row['Cauchy_tensile_GPa'])@inv.T
            design.append([1,e[0,0],e[1,1],e[2,2],2*e[1,2],2*e[0,2],2*e[0,1]])
            observed.append(s[[0,1,2,1,0,0],[0,1,2,2,2,1]])
        coefficients,_,rank,_=np.linalg.lstsq(np.asarray(design),np.asarray(observed),rcond=None)
        if rank!=7:raise ValueError('Independent slope system lacks full rank')
        fits['half' if half else 'full']=coefficients[1:].T
    return fits

def audit(report_path,allow_incomplete=False):
    package=ROOT/'deployment'/CASE;payload=(package/'manifest.json').read_bytes();config=json.loads(payload)
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen finite-strain package differs')
    if ast.dump(ast.parse((ROOT/'sei.py').read_text(encoding='utf-8-sig')))!=ast.dump(ast.parse((package/'sei.py').read_text(encoding='utf-8-sig'))):raise ValueError('VRH helper differs from frozen scientific code')
    spec=importlib.util.spec_from_file_location('frozen_gamma_strain_contract',package/'finite_strain_DFT_contract.py');contract=importlib.util.module_from_spec(spec);spec.loader.exec_module(contract)
    for point,expected in zip(config['points'],contract.states()):
        if any(point[k]!=v for k,v in expected.items()):raise ValueError('Frozen strain specification differs from the complete contract')
    report=json.loads(report_path.read_bytes())
    if report['case']!=CASE or report['package_manifest_sha256']!=sha(payload):raise ValueError('Slurm analysis belongs to a different source')
    by_index={v['index']:v for v in report['actual_raw_samples']};bindings={v['index']:v for v in report['raw_provenance']}
    if len(by_index)!=len(report['actual_raw_samples']) or set(by_index)!=set(bindings):raise ValueError('Unique matched derivative/provenance rows required')
    missing=sorted(set(range(24))-set(by_index))
    if report['missing_points']!=missing:raise ValueError('Declared missing indices differ')
    if missing and not allow_incomplete:raise ValueError('Exactly 24 points required; use explicit incomplete mode to audit raw data without fitting')
    parent_payload=(package/'parent_POSCAR').read_bytes();parent=read(io.StringIO(parent_payload.decode()),format='vasp')
    counts=Counter(parent.get_chemical_symbols());valences={'Li':3.,'P':5.,'O':6.}
    signature=[dict(atomspertype=counts['Li' if p['species']=='Li_sv' else p['species']],element='Li' if p['species']=='Li_sv' else p['species'],valence=valences['Li' if p['species']=='Li_sv' else p['species']],pseudopotential=p['titel']) for p in config['expected_PAW_metadata']]
    origin=config['baseline_archive'];origin_path=ROOT/'results/server_bundles'/origin['file']
    if origin_path.stat().st_size!=origin['bytes'] or sha(origin_path.read_bytes())!=origin['sha256'] or sha(parent_payload)!=config['baseline_CONTCAR_sha256']:raise ValueError('Actual parent source differs')
    prefix='campaigns/polymorph_relax_continuation_v1/gamma_Li3PO4/job_194844/relax2/'
    with zipfile.ZipFile(origin_path) as z,tempfile.TemporaryDirectory() as tmp:
        if z.read(prefix+'CONTCAR')!=parent_payload:raise ValueError('Undeformed parent is not original actual CONTCAR')
        leaf=Path(tmp);xml=z.read(prefix+'vasprun.xml');(leaf/'vasprun.xml').write_bytes(xml)
        require_same_paw(xml,signature);require_normal_gpu_termination(z.read(prefix+'OUTCAR'),z.read(prefix+'vasp.stdout'))
        q=charge_and_result(leaf);force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=float(abs(q['stress_VASP_kbar']).max()*.1)
        if q['charge_e']!=0 or q['NELECT']!=152 or force>.005 or stress>.05:raise ValueError('Actual neutral undeformed parent fails strict gates')
        actual_parent=read(leaf/'vasprun.xml',format='vasp-xml')
        _,d=find_mic(parent.positions-actual_parent.positions,parent.cell,pbc=True)
        if parent.get_chemical_symbols()!=actual_parent.get_chemical_symbols() or not np.allclose(parent.cell.array,actual_parent.cell.array,atol=1e-7,rtol=0) or max(d)>1e-6:raise ValueError('Actual baseline XML/CONTCAR mismatch')
        parent_check=dict(CONTCAR_sha256=sha(parent_payload),XML_sha256=sha(xml),force_eV_A=force,stress_component_GPa=stress)
    sources=candidates();rows=[];proofs=[];paw_hashes=set()
    for index in sorted(by_index):
        binding=bindings[index];matches=[]
        for entry in [s for s in sources if s['index']==index]:
            with verified_zip(entry) as z:
                prefix=f'campaigns/{CASE}/point_{index:02d}/job_{entry["job"]}/'
                if prefix+'relax/vasprun.xml' in z.namelist() and sha(z.read(prefix+'relax/vasprun.xml'))==binding['XML_sha256']:matches.append(entry)
        if not matches:raise ValueError('No retained closed actual raw output for point '+str(index))
        if len({e['job'] for e in matches})!=1:raise ValueError('Ambiguous actual source job')
        entry=matches[0];point=config['points'][index];f=np.asarray(point['deformation_gradient'])
        if not np.allclose(.5*(f.T@f-np.eye(3)),point['Green_Lagrange_strain'],atol=1e-12,rtol=0):raise ValueError('Finite deformation is not declared Green strain')
        prefix=f'campaigns/{CASE}/point_{index:02d}/job_{entry["job"]}/'
        with verified_zip(entry) as z,tempfile.TemporaryDirectory() as tmp:
            leaf=Path(tmp);names=z.namelist()
            if any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for n in names):raise ValueError('Unexpected licensed/cache payload')
            for name in ['POSCAR','INCAR','KPOINTS','CONTCAR','vasprun.xml']:(leaf/name).write_bytes(z.read(prefix+'relax/'+name))
            for name,source in [('POSCAR',point['POSCAR_file']),('INCAR','INCAR'),('KPOINTS','KPOINTS')]:
                if (leaf/name).read_bytes()!=(package/source).read_bytes():raise ValueError('Actual immutable strain input differs: '+name)
            provenance=json.loads(z.read(prefix+'provenance.json'));saved=json.loads(z.read(prefix+'point_result.json'));backend=json.loads(z.read(prefix+'relax/GPU_backend.json'))
            if provenance['point']!=point or provenance['package_manifest_sha256']!=sha(payload) or provenance['binary_sha256']!=config['required_binary_sha256']:raise ValueError('Actual point execution identity differs')
            if backend['binary_sha256']!=config['required_binary_sha256'] or backend['CPU_fallback_allowed'] or backend['Slurm_job_id']!=str(entry['job']) or not backend['CUDA_VISIBLE_DEVICES']:raise ValueError('Actual Slurm GPU backend differs')
            paw_hashes.add(provenance['PAW_sha256'])
            xml=(leaf/'vasprun.xml').read_bytes();cont=(leaf/'CONTCAR').read_bytes()
            if sha(xml)!=binding['XML_sha256'] or sha(cont)!=binding['CONTCAR_sha256'] or sha(xml)!=saved['XML_sha256'] or sha(cont)!=saved['CONTCAR_sha256'] or provenance['PAW_sha256']!=binding['PAW_sha256']:raise ValueError('Raw/report/provenance binding differs')
            require_same_paw(xml,signature);require_normal_gpu_termination(z.read(prefix+'relax/OUTCAR'),z.read(prefix+'relax/vasp.stdout'))
            q=charge_and_result(leaf);tree=ET.fromstring(xml)
            if q['charge_e']!=0 or q['NELECT']!=152 or len(q['forces_eV_A'])!=32:raise ValueError('Actual neutral gamma composition differs')
            def parameter(k):
                v=tree.find("parameters//i[@name='"+k+"']")
                if v is None:raise ValueError('Missing actual XML parameter '+k)
                return v.text.strip()
            for k,value in [('IBRION',2),('ISIF',2),('ISPIN',1),('NSW',200),('NELM',160)]:
                if int(parameter(k))!=value:raise ValueError('Actual strain relaxation branch differs: '+k)
            if float(parameter('ENMAX'))!=1050 or float(parameter('EDIFF'))!=1e-8 or parameter('GGA').upper()!='PE' or unshifted_gamma_mesh((leaf/'KPOINTS').read_text())!=[8,7,4] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=[8,7,4]:raise ValueError('Actual cut/k/PBE precision differs')
            for k in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']:
                if parameter(k).upper() not in ['F','FALSE','.FALSE.']:raise ValueError('Actual Hamiltonian differs')
            iterations=[len(c.findall('scstep')) for c in tree.findall('calculation')]
            if not iterations or any(n<=0 or n>=160 for n in iterations):raise ValueError('Unclosed strain SCF')
            initial=read(leaf/'POSCAR',format='vasp');actual=read(leaf/'vasprun.xml',format='vasp-xml');final=read(leaf/'CONTCAR',format='vasp')
            if initial.get_chemical_symbols()!=parent.get_chemical_symbols() or not np.allclose(initial.cell.array,parent.cell.array@f.T,atol=1e-8,rtol=0) or not np.allclose(initial.get_scaled_positions(wrap=False),parent.get_scaled_positions(wrap=False),atol=1e-8,rtol=0):raise ValueError('Not the actual parent affine strain')
            for atoms in [actual,final]:
                if atoms.get_chemical_symbols()!=parent.get_chemical_symbols() or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Imposed strain cell/species changed')
            _,d=find_mic(final.positions-actual.positions,actual.cell,pbc=True)
            if max(d)>1e-6:raise ValueError('Actual final XML/CONTCAR mismatch')
            force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());sigma=-np.asarray(q['stress_VASP_kbar'])*.1
            if not np.isfinite(sigma).all() or not np.isfinite(force) or force>config['force_limit_eV_A']:raise ValueError('Actual force/derivatives failed')
            row=dict(index=index,deformation_gradient=f.tolist(),Cauchy_tensile_GPa=sigma.tolist(),max_force_eV_A=force)
            if row!=by_index[index]:raise ValueError('Recomputed derivative sample differs')
            rows.append(row);proofs.append(dict(index=index,source_job=entry['job'],archive=entry['archive'].relative_to(ROOT).as_posix(),archive_sha256=entry['sha256'],XML_sha256=sha(xml),CONTCAR_sha256=sha(cont),max_force_eV_A=force,all_ionic_SCF_steps_verified=True,normal_GPU_termination_verified=True))
    if len(paw_hashes)!=1:raise ValueError('Point PAW bytes differ')
    tensor=None;independent=None
    if not missing:
        tensor=contract.fit(rows,config['force_limit_eV_A'],config['tensor_relative_range_limit'],config['tensor_asymmetry_limit_GPa'],config['B_G_range_limit'])
        fits=independent_fit(rows,config['points'])
        if not np.allclose(fits['full'],tensor['C_raw_GPa'],atol=1e-8,rtol=0) or not np.allclose(fits['half'],tensor['C_half_range_raw_GPa'],atol=1e-8,rtol=0):raise ValueError('Independent work-conjugate least-squares fit differs')
        independent=dict(full_rank_intercept_and_six_engineering_strains_verified=True,full_and_half_range_tensors_recomputed_independently=True)
        # Cross-host norm/division roundoff is separate from physical QA limits.
        # Keep raw matrices, gates, limits and every other report field exact.
        ratio_keys={'relative_tensor_range_difference','B_G_range_sensitivity'}
        for key in ratio_keys:
            left,right=tensor[key],report['tensor'][key]
            if left is None or right is None:
                if left!=right:raise ValueError('Missing derived metric differs')
            elif not np.isclose(left,right,atol=1e-12,rtol=1e-12):raise ValueError('Derived metric differs beyond cross-host roundoff')
        if {k:v for k,v in tensor.items() if k not in ratio_keys}!={k:v for k,v in report['tensor'].items() if k not in ratio_keys} or tensor['accepted']!=report['accepted']:raise ValueError('Slurm full tensor/report differs')
    elif report['tensor'] is not None or report['accepted']:raise ValueError('Incomplete strain report contains a tensor')
    return dict(case=CASE,source_report=report_path.relative_to(ROOT).as_posix(),source_report_sha256=sha(report_path.read_bytes()),package_manifest_sha256=sha(payload),all_available_closed_points_raw_reaudited=True,
        points_raw_verified=len(rows),missing_points=missing,full_24_points_verified=not missing,parent_raw_audit=parent_check,raw_evidence=proofs,
        tensor=tensor,independent_full_fit=independent,elastic_properties_admitted=bool(tensor and tensor['accepted']),
        native_IBRION6_result=False,full_phonon_stability_verified=False,fracture_toughness=None,ionic_conductivity_S_cm=None,multiobjective_ranking_admitted=False,
        analyzer_sha256=sha(Path(__file__).read_bytes()),checked_utc=datetime.now(timezone.utc).isoformat())

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--report',type=Path,required=True);p.add_argument('--allow-incomplete',action='store_true');p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    if args.output.exists():raise ValueError('Do not overwrite raw audits')
    report=audit(args.report.resolve(),args.allow_incomplete);args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');args.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(args.output),raw_points_verified=report['points_raw_verified'],missing=report['missing_points'],elastic_properties_admitted=report['elastic_properties_admitted'])))
