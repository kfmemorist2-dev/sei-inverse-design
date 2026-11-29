"""Reconstruct carbonate all24 raw strains, explicitly admitting only the point18 restart geometry."""
from pathlib import Path
from collections import Counter
import argparse,hashlib,importlib.util,io,json,re,sys,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from neb_raw_identity_contract import paw_signature,require_same_paw,require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result
from gamma_mesh_contract import unshifted_gamma_mesh
from recorded_input_encoding_contract import require_recorded_LF_input
from audit_gamma_all_closed_strains_v1 import independent_fit
ROOT=Path(__file__).resolve().parents[1];CASE='carbonate_finite_strain_GPU_v1'
sys.path.insert(0,str(ROOT))
def sha(b):return hashlib.sha256(b).hexdigest()
def entries():
 rows=[]
 for p in sorted((ROOT/'results/interim_closed_strain_audits'/CASE).rglob('*collection_receipt*.json')):
  data=json.loads(p.read_bytes())
  for v in data if isinstance(data,list) else [data]:
   local=v.get('local_file',v.get('local_archive'))
   if v.get('case')==CASE and local:rows.append(dict(index=v['index'],job=v['source_job'],path=ROOT/local,bytes=v['bytes'],sha256=v['sha256']))
 manifest=ROOT/'results/server_bundles/manifest_20261106T034130Z.json'
 for v in json.loads(manifest.read_bytes())['archives']:
  if v.get('campaign')==CASE and v.get('kind')=='independent_DFT_finite_strain_point':
   m=re.search(r'_point_([0-9]+)_job_([0-9]+)_',v['file'])
   if m is None:raise ValueError('Legacy source identity absent')
   rows.append(dict(index=int(m[1]),job=int(m[2]),path=ROOT/'results/server_bundles'/v['file'],bytes=v['bytes'],sha256=v['sha256']))
 receipt=json.loads((ROOT/'results/carbonate_remaining4_raw_evidence/archive195757/collection_receipt.json').read_bytes())
 for v in receipt['sources']:rows.append(dict(index=v['index'],job=v['source_job'],path=ROOT/receipt['local_file'],bytes=receipt['bytes'],sha256=receipt['sha256']))
 return rows

def checked_zip(entry):
 if entry['path'].stat().st_size!=entry['bytes'] or sha(entry['path'].read_bytes())!=entry['sha256']:raise ValueError('Actual raw transfer differs')
 return zipfile.ZipFile(entry['path'])
def equal_geometry(a,b):
 if a.get_chemical_symbols()!=b.get_chemical_symbols() or not np.allclose(a.cell.array,b.cell.array,atol=1e-7,rtol=0):raise ValueError('Actual geometry cell/species differs')
 if max(find_mic(a.positions-b.positions,b.cell,pbc=True)[1])>1e-6:raise ValueError('Actual evaluated geometry differs')
def audit():
 package=ROOT/'deployment'/CASE;payload=(package/'manifest.json').read_bytes();cfg=json.loads(payload);parent=read(package/'parent_POSCAR',format='vasp')
 for name,digest in cfg['files'].items():
  if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen scientific source changed')
 spec=importlib.util.spec_from_file_location('frozen_carbonate_contract',package/'finite_strain_DFT_contract.py');contract=importlib.util.module_from_spec(spec);spec.loader.exec_module(contract)
 for point,expected in zip(cfg['points'],contract.states()):
  if any(point[k]!=v for k,v in expected.items()):raise ValueError('Frozen strain definition differs')
 baseline=ROOT/'results/server_bundles'/cfg['baseline_archive']['file'];parent_proof={}
 if baseline.stat().st_size!=cfg['baseline_archive']['bytes'] or sha(baseline.read_bytes())!=cfg['baseline_archive']['sha256']:raise ValueError('Actual parent archive changed')
 with zipfile.ZipFile(baseline) as z,tempfile.TemporaryDirectory() as tmp:
  matches=[n for n in z.namelist() if n.endswith('/vasprun.xml') and sha(z.read(n))==cfg['baseline_XML_sha256']]
  if len(matches)!=1:raise ValueError('Unique actual parent XML required')
  prefix=matches[0][:-len('vasprun.xml')];xml=z.read(matches[0]);cont=z.read(prefix+'CONTCAR');leaf=Path(tmp);(leaf/'vasprun.xml').write_bytes(xml)
  if sha(cont)!=cfg['baseline_CONTCAR_sha256'] or cont!=(package/'parent_POSCAR').read_bytes():raise ValueError('Actual neutral parent binding differs')
  q=charge_and_result(leaf);require_normal_gpu_termination(z.read(prefix+'OUTCAR'),z.read(prefix+'vasp.stdout'));actual=read(leaf/'vasprun.xml',format='vasp-xml');equal_geometry(actual,parent);signature=paw_signature(xml)
  if Counter(actual.get_chemical_symbols())!={'Li':4,'C':2,'O':6} or q['charge_e']!=0 or q['NELECT']!=56:raise ValueError('Actual neutral carbonate parent differs')
  force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=float(abs(q['stress_VASP_kbar']*.1).max())
  if force>.005 or stress>.05 or abs(force-cfg['strict_parent_force_eV_A'])>1e-7 or abs(stress-cfg['strict_parent_stress_component_GPa'])>1e-7:raise ValueError('Actual parent force/stress gate failed')
  parent_proof=dict(XML_sha256=sha(xml),CONTCAR_sha256=sha(cont),max_force_eV_A=force,max_stress_component_GPa=stress,normal_GPU_termination_verified=True)
 restart=ROOT/'deployment/carbonate_strain18_restart_v1';rcfg=json.loads((restart/'manifest.json').read_bytes())
 for name,digest in rcfg['files'].items():
  if sha((restart/name).read_bytes())!=digest:raise ValueError('Frozen restart source changed')
 if rcfg['original_scientific_package_sha256']!=sha(payload):raise ValueError('Restart belongs to another source')
 failed=json.loads((restart/'source_audit.json').read_bytes());failed_zip=ROOT/'results/failed_strain_recovery_point18/job_195053/failed_source195030.zip'
 if sha(failed_zip.read_bytes())!=failed['sha256']:raise ValueError('Failed source archive changed')
 with zipfile.ZipFile(failed_zip) as z:
  if z.read('campaigns/'+CASE+'/point_18/job_195030/relax/CONTCAR')!=(restart/'restart_POSCAR').read_bytes():raise ValueError('Actual failed source geometry differs')
 candidates=entries();rows=[];proofs=[];combined_paw=set()
 for index in range(24):
  choices=[]
  for entry in [e for e in candidates if e['index']==index]:
   with checked_zip(entry) as z:
    prefix=f'campaigns/{CASE}/point_{index:02d}/job_{entry["job"]}/'
    if prefix+'point_result.json' in z.namelist():choices.append((entry,sha(z.read(prefix+'relax/vasprun.xml'))))
  if not choices or len({(e['job'],h) for e,h in choices})!=1:raise ValueError('Missing or ambiguous actual point '+str(index))
  entry=choices[0][0];point=cfg['points'][index];f=np.asarray(point['deformation_gradient']);prefix=f'campaigns/{CASE}/point_{index:02d}/job_{entry["job"]}/'
  with checked_zip(entry) as z,tempfile.TemporaryDirectory() as tmp:
   if any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for n in z.namelist()):raise ValueError('Private payload in actual archive')
   leaf=Path(tmp)
   for name in ['POSCAR','INCAR','KPOINTS','CONTCAR','vasprun.xml']:(leaf/name).write_bytes(z.read(prefix+'relax/'+name))
   encoding=json.loads(z.read(prefix+'relax/input_text_encoding.json')) if prefix+'relax/input_text_encoding.json' in z.namelist() else None
   for name,source in [('POSCAR',restart/'restart_POSCAR' if index==18 else package/point['POSCAR_file']),('INCAR',package/'INCAR'),('KPOINTS',package/'KPOINTS')]:
    actual_bytes=(leaf/name).read_bytes();frozen=source.read_bytes()
    if actual_bytes!=frozen:
     if encoding is None:raise ValueError('Unrecorded input change at '+str(index)+' '+name)
     require_recorded_LF_input(name,frozen,actual_bytes,sha(frozen),encoding)
   if dict(Incar.from_file(leaf/'INCAR'))!=dict(Incar.from_file(package/'INCAR')):raise ValueError('Actual numerical INCAR changed')
   prov=json.loads(z.read(prefix+'provenance.json'));saved=json.loads(z.read(prefix+'point_result.json'));state=json.loads(z.read(prefix+'status.json'));backend=json.loads(z.read(prefix+'relax/GPU_backend.json'))
   if prov['point']!=point or prov['package_manifest_sha256']!=sha(payload) or saved['package_manifest_sha256']!=sha(payload) or state['stage']!='strain_point_complete':raise ValueError('Actual point execution identity differs')
   if index==18:
    if entry['job']!=195055 or prov['restart_contract_sha256']!=sha((restart/'manifest.json').read_bytes()) or prov['source_failed_job']!=195030 or prov['source_restart_CONTCAR_sha256']!=rcfg['source_CONTCAR_sha256'] or z.read(prefix+'executed_driver.py')!=(restart/'run_carbonate_strain18_restart_v1.py').read_bytes():raise ValueError('Explicit point18 continuation lineage differs')
   if backend['binary_sha256']!=cfg['required_binary_sha256'] or backend['Slurm_job_id']!=str(entry['job']) or backend['CPU_fallback_allowed'] or not backend['CUDA_VISIBLE_DEVICES'] or prov['binary_sha256']!=cfg['required_binary_sha256']:raise ValueError('Actual Slurm GPU execution differs')
   combined_paw.add(prov['PAW_sha256']);xml=(leaf/'vasprun.xml').read_bytes();require_same_paw(xml,signature);require_normal_gpu_termination(z.read(prefix+'relax/OUTCAR'),z.read(prefix+'relax/vasp.stdout'));tree=ET.fromstring(xml);q=charge_and_result(leaf)
   def param(k):
    n=tree.find("parameters//i[@name='"+k+"']")
    if n is None:raise ValueError('Missing actual parameter '+k)
    return n.text.strip()
   for k,v in [('IBRION',2),('ISIF',2),('ISPIN',1),('ISYM',2),('NSW',200),('NELM',160),('ISMEAR',0)]:
    if int(param(k))!=v:raise ValueError('Actual branch differs '+k)
   for k,v in [('ENMAX',1050),('EDIFF',1e-8),('EDIFFG',-.003),('SIGMA',.05),('POTIM',.2)]:
    if float(param(k))!=v:raise ValueError('Actual precision differs '+k)
   if param('GGA').upper()!='PE' or any(param(k).upper() not in ['F','FALSE','.FALSE.'] for k in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']) or unshifted_gamma_mesh((leaf/'KPOINTS').read_text())!=[10,10,7] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=[10,10,7]:raise ValueError('Actual PBE/cut/k differs')
   iterations=[len(c.findall('scstep')) for c in tree.findall('calculation')]
   if not iterations or any(n<=0 or n>=160 for n in iterations) or q['charge_e']!=0 or q['NELECT']!=56 or len(q['forces_eV_A'])!=12:raise ValueError('Actual SCF/neutral model differs')
   initial=read(leaf/'POSCAR',format='vasp');actual=read(leaf/'vasprun.xml',format='vasp-xml');cont=read(leaf/'CONTCAR',format='vasp')
   if not np.allclose(initial.cell.array,parent.cell.array@f.T,atol=1e-8,rtol=0):raise ValueError('Prescribed finite cell differs')
   if index!=18 and not np.allclose(initial.get_scaled_positions(wrap=False),parent.get_scaled_positions(wrap=False),atol=1e-8,rtol=0):raise ValueError('Original point is not affine parent')
   for atoms in [initial,actual,cont]:
    if atoms.get_chemical_symbols()!=parent.get_chemical_symbols() or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Actual fixed cell/order differs')
   equal_geometry(actual,cont);force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());sigma=-q['stress_VASP_kbar']*.1
   if not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(sigma).all() or force>cfg['force_limit_eV_A'] or abs(force-saved['max_force_eV_A'])>1e-7 or not np.allclose(sigma,saved['Cauchy_tensile_GPa'],atol=1e-7,rtol=0) or sha(xml)!=saved['XML_sha256'] or sha((leaf/'CONTCAR').read_bytes())!=saved['CONTCAR_sha256']:raise ValueError('Actual derivatives/force/output binding failed')
   rows.append(dict(index=index,deformation_gradient=f.tolist(),Cauchy_tensile_GPa=sigma.tolist(),max_force_eV_A=force));proofs.append(dict(index=index,source_job=entry['job'],archive=entry['path'].relative_to(ROOT).as_posix(),archive_sha256=entry['sha256'],XML_sha256=sha(xml),CONTCAR_sha256=sha((leaf/'CONTCAR').read_bytes()),normal_GPU_termination_verified=True,all_ionic_SCF_steps_verified=True,explicit_restart_geometry_only=index==18))
 if len(combined_paw)!=1:raise ValueError('Actual PAW bytes changed between points')
 tensor=contract.fit(rows,cfg['force_limit_eV_A'],cfg['tensor_relative_range_limit'],cfg['tensor_asymmetry_limit_GPa'],cfg['B_G_range_limit']);independent=independent_fit(rows,cfg['points'])
 if not np.allclose(independent['full'],tensor['C_raw_GPa'],atol=1e-8,rtol=0) or not np.allclose(independent['half'],tensor['C_half_range_raw_GPa'],atol=1e-8,rtol=0):raise ValueError('Independent Green/PK2 tensor fit differs')
 return dict(case=CASE,package_manifest_sha256=sha(payload),points_raw_verified=24,full_24_points_verified=True,parent_raw_audit=parent_proof,raw_evidence=proofs,actual_raw_samples=rows,actual_PAW_sha256=next(iter(combined_paw)),tensor=tensor,independent_full_fit_verified=True,elastic_properties_admitted=tensor['accepted'],full_phonon_stability_verified=False,tensor_cutoff_and_kpoint_sensitivity_verified=False,fracture_toughness=None,ionic_conductivity_S_cm=None,multiobjective_ranking_admitted=False,analyzer_sha256=sha(Path(__file__).read_bytes()))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 if a.output.exists():raise FileExistsError('Preserve prior audits')
 report=audit();a.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');a.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes());print(json.dumps(dict(points_raw_verified=24,accepted=report['elastic_properties_admitted'],tensor=report['tensor'])))
