"""Independent actual-raw audit of the bounded carbonate shear pilot."""
from pathlib import Path
import argparse,hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from collect_carbonate_chunked_pilot_v3 import validate as validate_archive
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from recorded_input_encoding_contract import require_recorded_LF_input
from gamma_mesh_contract import unshifted_gamma_mesh
from vasp_runtime_precision_contract import require_actual_ediff
ROOT=Path(__file__).resolve().parents[1]
CASE='carbonate_chunked_force_refinement_GPU_v3'
def sha(b):return hashlib.sha256(b).hexdigest()
def geometry_distance(a,b):
 if a.get_chemical_symbols()!=b.get_chemical_symbols() or not np.allclose(a.cell.array,b.cell.array,atol=1e-7,rtol=0):raise ValueError('Species or fixed cell differs')
 return float(max(find_mic(a.positions-b.positions,b.cell,pbc=True)[1]))
def source_preflight():
 import audit_carbonate_all24_strains_v1 as original
 actual=original.audit();package=ROOT/'deployment'/CASE;cfg=json.loads((package/'manifest.json').read_bytes());source=json.loads((ROOT/'results/carbonate_chunked_pilot_submission_v3.json').read_bytes())
 if sha((package/'manifest.json').read_bytes()).lower()!=source['package_manifest_sha256'].lower():raise ValueError('Submitted package differs')
 for name,digest in cfg['files'].items():
  if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen file differs '+name)
 if cfg['expected_PAW_sha256']!=actual['actual_PAW_sha256']:raise ValueError('Reaudited source PAW differs')
 evidence={r['index']:r for r in actual['raw_evidence']}
 if len(cfg['points'])!=24 or set(evidence)!=set(range(24)):raise ValueError('Original strain coverage differs')
 for index,point in enumerate(cfg['points']):
  old=evidence[index]
  if point['index']!=index or point['source_CONTCAR_sha256']!=old['CONTCAR_sha256'] or point['source_XML_sha256']!=old['XML_sha256']:
   raise ValueError('Reaudited closed source differs')
  if sha((package/point['POSCAR_file']).read_bytes())!=old['CONTCAR_sha256']:
   raise ValueError('Frozen restart seed differs from original closed output')
 if cfg['force_limit_eV_A']!=.0001 or cfg['ionic_steps_per_process']!=8 or cfg['maximum_relaxation_processes']!=64 or cfg['required_consecutive_force_gates']!=2 or not cfg['independent_final_static_required']:raise ValueError('Recovery contract differs')
 return package,cfg,source

def audit_leaf(z,prefix,position,relax,package,cfg,job,index):
 encoding=json.loads(z.read(prefix+'input_text_encoding.json'));inc_bytes=z.read(prefix+'INCAR');pos=z.read(prefix+'POSCAR');kpoints=z.read(prefix+'KPOINTS')
 for name,frozen,executed in [('POSCAR',position,pos),('KPOINTS',(package/'KPOINTS').read_bytes(),kpoints),('INCAR',inc_bytes,inc_bytes)]:require_recorded_LF_input(name,frozen,executed,sha(frozen),encoding)
 desired=Incar.from_file(package/'template_INCAR');desired.update(NSW=8 if relax else 0,IBRION=2 if relax else -1,ISIF=2)
 inc=Incar.from_str(inc_bytes.decode())
 if dict(inc)!=dict(desired):raise ValueError('Actual generated INCAR differs')
 xml=z.read(prefix+'vasprun.xml');tree=ET.fromstring(xml);require_same_paw(xml,cfg['actual_PAW_signature']);outcar=z.read(prefix+'OUTCAR');require_normal_gpu_termination(outcar,z.read(prefix+'vasp.stdout'))
 backend=json.loads(z.read(prefix+'GPU_backend.json'))
 if backend['Slurm_job_id']!=str(job) or backend['binary_sha256']!=cfg['required_binary_sha256'] or backend['CPU_fallback_allowed'] or not backend['CUDA_VISIBLE_DEVICES']:raise ValueError('Actual Slurm GPU backend differs')
 def param(k):
  node=tree.find("parameters//i[@name='"+k+"']")
  if node is None:raise ValueError('Missing runtime parameter '+k)
  return node.text.strip()
 for k in ['IBRION','NSW','ISIF','ISPIN','ISYM','NELM','ISMEAR']:
  if int(param(k))!=inc[k]:raise ValueError('Actual runtime branch differs: '+k)
 for k,v in [('ENMAX',cfg['ENCUT_eV']),('EDIFFG',-.0001),('POTIM',.2),('SIGMA',.05)]:
  if float(param(k))!=v:raise ValueError('Actual runtime precision differs: '+k)
 precision=require_actual_ediff(outcar,1e-9,param('EDIFF'))
 if param('GGA').upper()!='PE' or any(param(k).upper() not in ['F','FALSE','.FALSE.'] for k in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']):raise ValueError('Actual Hamiltonian differs')
 if unshifted_gamma_mesh(kpoints.decode())!=cfg['kmesh'] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=cfg['kmesh']:raise ValueError('Actual k mesh differs')
 steps=tree.findall('calculation');iterations=[len(c.findall('scstep')) for c in steps]
 if not 1<=len(steps)<=8 or any(n<=0 or n>=160 for n in iterations) or (not relax and len(steps)!=1):raise ValueError('SCF or bounded ionic-step gate failed')
 with tempfile.TemporaryDirectory() as tmp:
  leaf=Path(tmp);(leaf/'vasprun.xml').write_bytes(xml);q=charge_and_result(leaf);actual=read(leaf/'vasprun.xml',format='vasp-xml')
 initial=read(io.StringIO(pos.decode()),format='vasp');cont_bytes=z.read(prefix+'CONTCAR');cont=read(io.StringIO(cont_bytes.decode()),format='vasp');prescribed=read(package/cfg['points'][index]['POSCAR_file'],format='vasp')
 for atoms in [initial,actual,cont]:
  geometry_distance(atoms,prescribed)
  if len(atoms)!=12 or not np.isfinite(atoms.positions).all() or np.linalg.det(atoms.cell.array)<=0:raise ValueError('Invalid fixed-strain geometry')
 if q['charge_e']!=0 or q['NELECT']!=56:raise ValueError('Actual charge state differs')
 separation=geometry_distance(actual,cont)
 if relax and separation>1e-6 and len(steps)!=8:raise ValueError('Unevaluated restart outside frozen ionic cap')
 if not relax and (separation>1e-6 or geometry_distance(actual,initial)>1e-6):raise ValueError('Final static geometry moved')
 force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=-q['stress_VASP_kbar']*.1;free=float(steps[-1].find("energy/i[@name='e_fr_energy']").text)
 if not np.isfinite(q['energy_eV']) or not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(stress).all() or abs(free-q['energy_eV'])/12>.0001:raise ValueError('Nonfinite/inconsistent derivative energy semantics')
 memory=json.loads(z.read(prefix+'resident_memory_samples.json'))
 if not memory or any(not isinstance(v.get('pid'),int) or v['pid']<=0 or not isinstance(v.get('VmRSS_KiB'),int) or v['VmRSS_KiB']<0 for v in memory):raise ValueError('Actual own-process memory samples absent/invalid')
 row=dict(energy_eV=q['energy_eV'],max_force_eV_A=force,Cauchy_tensile_GPa=stress.tolist(),ionic_steps=len(steps),XML_sha256=sha(xml),CONTCAR_sha256=sha(cont_bytes),POSCAR_sha256=sha(pos),INCAR_sha256=sha(inc_bytes),point_force_accepted=force<=.0001)
 proof=dict(free_energy_eV=free,actual_NELECT=56,charge_e=0,all_SCF_steps_verified=True,normal_GPU_termination_verified=True,maximum_sampled_resident_KiB=max(v['VmRSS_KiB'] for v in memory),memory_PIDs=sorted(set(v['pid'] for v in memory)),runtime_EDIFF_evidence=precision,XML_CONTCAR_difference_A=separation,derivatives_at_last_evaluated_XML_geometry_only=True)
 return row,proof,cont_bytes

def audit(receipt_path=None, *, prepared=None):
 package,cfg,source=prepared or source_preflight();result=dict(case=CASE,source_only=receipt_path is None,original_carbonate_all24_raw_reaudited=True,closed_source_geometry_bound=True,new_points_raw_verified=0,raw_recovery_strain_point_accepted=False,elastic_properties_admitted=False,stable_phase_proven=False,ionic_conductivity_S_cm=None,memory_improvement_verified=False,analyzer_sha256=sha(Path(__file__).read_bytes()))
 if receipt_path is None:return result
 receipt=json.loads(receipt_path.read_bytes());archive=ROOT/receipt['local_file']
 if receipt.get('array_job') is None:
  validate_archive(archive,receipt,source);job=source['job'];index=8
  if receipt['source_scheduler_state']!='COMPLETED':raise ValueError('Actual terminal successful recovery required')
  with zipfile.ZipFile(archive) as z:
   scheduler=z.read('source_scontrol.txt').decode()
  host=re.search(r'(?:^|\s)NodeList=(gpu0[123])(?:\s|$)',scheduler)
  if host is None:raise ValueError('Actual scheduler host absent')
  node=host[1]
 else:
  array=json.loads((ROOT/'results/carbonate_chunked_remaining_GPU_v3_submission.json').read_bytes())
  job=receipt['source_job'];index=receipt['point'];node=receipt['scheduler_node']
  if (index not in set(range(24))-{8} or array['job']!=receipt['array_job'] or receipt['worker_exit_code']!=0
      or node not in array['eligible_nodes'] or array['package_manifest_sha256'].lower()!=source['package_manifest_sha256'].lower()
      or receipt['scheduler_row']!=f"{array['job']}_{index}|{job}|COMPLETED|0:0|{node}"):
   raise ValueError('Actual array member does not have successful GPU closure')
  if archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256'] or receipt['scientific_admission']:
   raise ValueError('Array transfer identity differs')
  with zipfile.ZipFile(archive) as z:
   if sha(z.read('executed_archiver.py'))!=array['archiver_sha256']:raise ValueError('Executed array archiver differs')
   names=z.namelist()
   if len(names)!=len(set(names)) or len(names)!=receipt['files']+1 or any(
       Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} or '..' in Path(n).parts for n in names):
    raise ValueError('Unexpected public archive payload')
 prefix=f'campaigns/{CASE}/point_{index:02d}/job_{job}/'
 with zipfile.ZipFile(archive) as z:
  if z.read(prefix+'executed_driver.py')!=(package/'run_carbonate_chunked_force_refinement_GPU_v2.py').read_bytes() or json.loads(z.read(prefix+'frozen_manifest.json'))!=cfg:raise ValueError('Actual frozen execution differs')
  state=json.loads(z.read(prefix+'status.json'));saved=json.loads(z.read(prefix+'result.json'));provenance=json.loads(z.read(prefix+'provenance.json'))
  if state['stage']!='closed_point_requires_raw_audit' or state['Slurm_job']!=str(job) or state['hostname']!=node or state['DFT_property_admitted'] or state['CPU_fallback_allowed']:raise ValueError('Actual recovery state/placement differs')
  if state['package_manifest_sha256'].lower()!=source['package_manifest_sha256'].lower():raise ValueError('Actual package differs')
  if provenance['PAW_sha256']!=cfg['expected_PAW_sha256'] or provenance['seed_sha256']!=cfg['points'][index]['source_CONTCAR_sha256'] or not provenance['source_geometry_only'] or provenance['package_manifest_sha256'].lower()!=source['package_manifest_sha256'].lower():raise ValueError('Actual source provenance differs')
  points=saved['points'];labels=[v['label'] for v in points];chunks=labels[:-1]
  if not 2<=len(chunks)<=64 or chunks!=['relax_chunk_'+str(i).zfill(2) for i in range(1,len(chunks)+1)] or labels[-1]!='final_static' or json.loads(z.read(prefix+'partial_result.json'))['points']!=points:raise ValueError('Closed sequential history differs')
  actual={n[len(prefix):].split('/')[0] for n in z.namelist() if n.startswith(prefix) and n.endswith('/vasprun.xml')}
  if actual!=set(labels):raise ValueError('Unreported or missing actual quantum stage')
  position=(package/cfg['points'][index]['POSCAR_file']).read_bytes();consecutive=0;proofs=[]
  for savedrow in points:
   label=savedrow['label'];relax=label!='final_static';row,proof,cont=audit_leaf(z,prefix+label+'/',position,relax,package,cfg,job,index)
   if any(savedrow[k]!=row[k] for k in ['XML_sha256','CONTCAR_sha256','POSCAR_sha256','INCAR_sha256','ionic_steps','point_force_accepted']) or abs(savedrow['energy_eV']-row['energy_eV'])>1e-8 or abs(savedrow['max_force_eV_A']-row['max_force_eV_A'])>1e-8 or not np.allclose(savedrow['Cauchy_tensile_GPa'],row['Cauchy_tensile_GPa'],atol=1e-8,rtol=0):raise ValueError('Actual raw derivatives/report differs')
   proofs.append(dict(label=label,**row,**proof))
   if relax:
    consecutive=consecutive+1 if row['point_force_accepted'] else 0
    if consecutive>=2 and label!=chunks[-1]:raise ValueError('Did not stop at first two force gates')
    position=cont
  if saved['index']!=index or not saved['requires_independent_raw_audit'] or consecutive<2 or not row['point_force_accepted'] or saved['final_parent_stage']!=chunks[-1] or saved['point']!=cfg['points'][index] or not saved['provisional_point_accepted'] or saved['DFT_property_admitted'] or saved['strained_cell_zero_stress_gate_applied']:raise ValueError('Independent final fixed-strain force gate failed')
 result.update(source_job=job,source_archive_receipt=receipt,new_points_raw_verified=1,raw_recovery_strain_point_accepted=True,raw_checks=proofs,final_reference=proofs[-1],point=cfg['points'][index],strained_cell_zero_stress_gate_applied=False,requires_full24_tensor_revalidation=True)
 return result
if __name__=='__main__':
 p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--source-only',action='store_true');g.add_argument('--receipt',type=Path);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 if a.output.exists():raise FileExistsError('Retain earlier audits')
 report=audit(a.receipt);a.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');print(json.dumps(dict(source_only=report['source_only'],new_points_raw_verified=report['new_points_raw_verified'],raw_recovery_strain_point_accepted=report['raw_recovery_strain_point_accepted'])))
