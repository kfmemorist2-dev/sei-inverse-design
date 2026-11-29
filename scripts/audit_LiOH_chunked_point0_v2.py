"""Independent actual-raw audit of the bounded fixed-strain LiOH point0 recovery."""
from pathlib import Path
import argparse,hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from audit_LiOH_soft_strain_v1 import source_preflight as original_preflight
from collect_LiOH_chunked_point0_v2 import RECOVERY_CASES, validate as validate_archive
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from recorded_input_encoding_contract import require_recorded_LF_input
from gamma_mesh_contract import unshifted_gamma_mesh
from vasp_runtime_precision_contract import require_actual_ediff
ROOT=Path(__file__).resolve().parents[1]
CASE='LiOH_soft_point0_chunked_GPU_v2'
def sha(b):return hashlib.sha256(b).hexdigest()
def geometry_distance(a,b):
 if a.get_chemical_symbols()!=b.get_chemical_symbols() or not np.allclose(a.cell.array,b.cell.array,atol=1e-7,rtol=0):raise ValueError('Species or fixed cell differs')
 return float(max(find_mic(a.positions-b.positions,b.cell,pbc=True)[1]))
def source_preflight(point_index=0):
 case, submission, _, _ = RECOVERY_CASES[point_index]
 failed_job = {0:195680,4:195579}[point_index]
 old,original,submitted,parent=original_preflight();package=ROOT/'deployment'/case;cfg=json.loads((package/'manifest.json').read_bytes());source=json.loads((ROOT/'results'/(submission+'.json')).read_bytes())
 if sha((package/'manifest.json').read_bytes())!=source['package_manifest_sha256']:raise ValueError('Submitted recovery package differs')
 for name,digest in cfg['files'].items():
  if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen recovery input differs: '+name)
 if (package/'prescribed_strain_POSCAR').read_bytes()!=(old/original['points'][point_index]['POSCAR_file']).read_bytes() or (package/'original_manifest.json').read_bytes()!=(old/'manifest.json').read_bytes() or cfg['point']!=original['points'][point_index] or (package/'template_INCAR').read_bytes()!=(old/'INCAR').read_bytes() or (package/'KPOINTS').read_bytes()!=(old/'KPOINTS').read_bytes():raise ValueError('Original scientific contract changed')
 expected=dict(force_limit_eV_A=.0001,ionic_steps_per_process=8,maximum_relaxation_processes=64,required_consecutive_force_gates=2,source_failed_quantum_labels_reused=False,independent_final_static_required=True,zero_stress_gate_applied_to_strained_cell=False,CPU_scientific_fallback=False,failed_source_job=failed_job)
 if any(cfg[k]!=v for k,v in expected.items()):raise ValueError('Recovery acceptance scope changed')
 evidence=json.loads((package/'failed_geometry_evidence.json').read_bytes());receipt=json.loads((ROOT/evidence['source_receipt']).read_bytes());archive=ROOT/receipt['local_file']
 if receipt['source_job']!=failed_job or receipt['source_scheduler_state']!='FAILED' or sha(archive.read_bytes())!=receipt['sha256'] or archive.stat().st_size!=receipt['bytes'] or evidence['closed_quantum_label_admitted']:raise ValueError('Actual failed source evidence differs')
 with zipfile.ZipFile(archive) as z:
  if receipt['source_work']!=f'campaigns/LiOH_soft_strain_GPU_v1/point_{point_index:02d}/job_{failed_job}' or cfg['failed_source_work']!=receipt['source_work'] or receipt['index']!=point_index or z.read('frozen_manifest.json')!=(old/'manifest.json').read_bytes():raise ValueError('Specific original failed execution differs')
  seed=z.read(receipt['source_work']+'/relax/CONTCAR')
  scheduler=z.read(receipt['scheduler_proof_member']).decode()
  if point_index==0:
   terminal=any(x.split('|')[:4]==['195680','195579_0','FAILED','1:0'] for x in scheduler.splitlines())
  else:
   fields=dict(re.findall(r'(?:^|\s)(\w+)=([^\s]+)',scheduler))
   terminal=all(fields.get(k)==v for k,v in dict(JobId=str(failed_job),ArrayJobId='195579',ArrayTaskId='4',JobState='FAILED',ExitCode='1:0').items())
  state=json.loads(z.read(receipt['source_work']+'/status.json'))
  if not terminal or state['point']!=point_index or state['stage']!='failed_requires_review' or 'exit status 137' not in state['error']:raise ValueError('Actual terminal failed source proof absent')
 if seed!=(package/'restart_seed_POSCAR').read_bytes() or sha(seed)!=cfg['seed_sha256']:raise ValueError('Recovery seed is not actual retained geometry')
 prescribed=read(package/'prescribed_strain_POSCAR',format='vasp');initial=read(package/'restart_seed_POSCAR',format='vasp');geometry_distance(initial,prescribed)
 if len(initial)!=6 or cfg['expected_PAW_sha256']!=original['source_actual_PAW_sha256']:raise ValueError('Actual model/PAW source differs')
 return package,cfg,source

def audit_leaf(z,prefix,position,relax,package,cfg,job):
 encoding=json.loads(z.read(prefix+'input_text_encoding.json'));inc_bytes=z.read(prefix+'INCAR');pos=z.read(prefix+'POSCAR');kpoints=z.read(prefix+'KPOINTS')
 for name,frozen,executed in [('POSCAR',position,pos),('KPOINTS',(package/'KPOINTS').read_bytes(),kpoints),('INCAR',inc_bytes,inc_bytes)]:require_recorded_LF_input(name,frozen,executed,sha(frozen),encoding)
 desired=Incar.from_file(package/'template_INCAR');desired.update(NSW=8 if relax else 0,IBRION=2 if relax else -1,ISIF=2)
 inc=Incar.from_str(inc_bytes.decode())
 # pymatgen's SYSTEM label capitalization varies between environments.
 for settings in (inc,desired):
  settings['SYSTEM']=settings['SYSTEM'].casefold()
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
 for k,v in [('ENMAX',950),('EDIFFG',-.0001),('POTIM',.2),('SIGMA',.05)]:
  if float(param(k))!=v:raise ValueError('Actual runtime precision differs: '+k)
 precision=require_actual_ediff(outcar,1e-9,param('EDIFF'))
 if param('GGA').upper()!='PE' or any(param(k).upper() not in ['F','FALSE','.FALSE.'] for k in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']):raise ValueError('Actual Hamiltonian differs')
 if unshifted_gamma_mesh(kpoints.decode())!=[12,12,10] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=[12,12,10]:raise ValueError('Actual k mesh differs')
 steps=tree.findall('calculation');iterations=[len(c.findall('scstep')) for c in steps]
 if not 1<=len(steps)<=8 or any(n<=0 or n>=160 for n in iterations) or (not relax and len(steps)!=1):raise ValueError('SCF or bounded ionic-step gate failed')
 with tempfile.TemporaryDirectory() as tmp:
  leaf=Path(tmp);(leaf/'vasprun.xml').write_bytes(xml);q=charge_and_result(leaf);actual=read(leaf/'vasprun.xml',format='vasp-xml')
 initial=read(io.StringIO(pos.decode()),format='vasp');cont_bytes=z.read(prefix+'CONTCAR');cont=read(io.StringIO(cont_bytes.decode()),format='vasp');prescribed=read(package/'prescribed_strain_POSCAR',format='vasp')
 for atoms in [initial,actual,cont]:
  geometry_distance(atoms,prescribed)
  if len(atoms)!=6 or not np.isfinite(atoms.positions).all() or np.linalg.det(atoms.cell.array)<=0:raise ValueError('Invalid fixed-strain geometry')
 if q['charge_e']!=0 or q['NELECT']!=20:raise ValueError('Actual charge state differs')
 separation=geometry_distance(actual,cont)
 if relax and separation>1e-6 and len(steps)!=8:raise ValueError('Unevaluated restart outside frozen ionic cap')
 if not relax and (separation>1e-6 or geometry_distance(actual,initial)>1e-6):raise ValueError('Final static geometry moved')
 force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=-q['stress_VASP_kbar']*.1;free=float(steps[-1].find("energy/i[@name='e_fr_energy']").text)
 if not np.isfinite(q['energy_eV']) or not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(stress).all() or abs(free-q['energy_eV'])/6>.0001:raise ValueError('Nonfinite/inconsistent derivative energy semantics')
 memory=json.loads(z.read(prefix+'resident_memory_samples.json'))
 if not memory or any(not isinstance(v.get('pid'),int) or v['pid']<=0 or not isinstance(v.get('VmRSS_KiB'),int) or v['VmRSS_KiB']<0 for v in memory):raise ValueError('Actual own-process memory samples absent/invalid')
 row=dict(energy_eV=q['energy_eV'],max_force_eV_A=force,Cauchy_tensile_GPa=stress.tolist(),ionic_steps=len(steps),XML_sha256=sha(xml),CONTCAR_sha256=sha(cont_bytes),POSCAR_sha256=sha(pos),INCAR_sha256=sha(inc_bytes),point_force_accepted=force<=.0001)
 proof=dict(free_energy_eV=free,actual_NELECT=20,charge_e=0,all_SCF_steps_verified=True,normal_GPU_termination_verified=True,maximum_sampled_resident_KiB=max(v['VmRSS_KiB'] for v in memory),memory_PIDs=sorted(set(v['pid'] for v in memory)),runtime_EDIFF_evidence=precision,XML_CONTCAR_difference_A=separation,derivatives_at_last_evaluated_XML_geometry_only=True)
 return row,proof,cont_bytes

def audit(receipt_path=None,point_index=0):
 package,cfg,source=source_preflight(point_index);case=cfg['case'];result=dict(case=case,source_only=receipt_path is None,original_native_and_five_strain_seeds_reaudited=True,actual_failed_source_geometry_bound=True,new_points_raw_verified=0,raw_recovery_strain_point_accepted=False,elastic_properties_admitted=False,stable_phase_proven=False,ionic_conductivity_S_cm=None,memory_improvement_verified=False,analyzer_sha256=sha(Path(__file__).read_bytes()))
 if receipt_path is None:return result
 receipt=json.loads(receipt_path.read_bytes());archive=ROOT/receipt['local_file'];checksource=dict(source,material='LiOH');validate_archive(archive,receipt,checksource,point_index);job=source['Slurm_job'];prefix=f'campaigns/{case}/job_{job}/'
 if receipt['source_scheduler_state']!='COMPLETED' or receipt['source_work']!=prefix.rstrip('/'):raise ValueError('Actual terminal successful recovery required')
 with zipfile.ZipFile(archive) as z:
  if z.read(prefix+'executed_driver.py')!=(package/('run_'+case+'.py')).read_bytes() or json.loads(z.read(prefix+'frozen_manifest.json'))!=cfg:raise ValueError('Actual frozen execution differs')
  state=json.loads(z.read(prefix+'status.json'));saved=json.loads(z.read(prefix+'result.json'));provenance=json.loads(z.read(prefix+'provenance.json'))
  if state['stage']!='closed_point_requires_raw_audit' or state['Slurm_job']!=str(job) or state['hostname'] not in (['gpu01','gpu02','gpu03'] if job in (195754, 195799) else ['gpu01','gpu02']) or state['DFT_property_admitted'] or state['CPU_fallback_allowed']:raise ValueError('Actual recovery state/placement differs')
  scheduler=z.read('source_scheduler_scontrol.txt').decode()
  if not re.search(r'(?:^|\s)NodeList='+re.escape(state['hostname'])+r'(?:\s|$)',scheduler) or state['package_manifest_sha256']!=source['package_manifest_sha256']:raise ValueError('Actual scheduler host/package differs')
  if provenance['PAW_sha256']!=cfg['expected_PAW_sha256'] or provenance['seed_sha256']!=cfg['seed_sha256'] or not provenance['source_geometry_only'] or provenance['package_manifest_sha256']!=source['package_manifest_sha256']:raise ValueError('Actual source provenance differs')
  points=saved['points'];labels=[v['label'] for v in points];chunks=labels[:-1]
  if not 2<=len(chunks)<=64 or chunks!=['relax_chunk_'+str(i).zfill(2) for i in range(1,len(chunks)+1)] or labels[-1]!='final_static' or json.loads(z.read(prefix+'partial_result.json'))['points']!=points:raise ValueError('Closed sequential history differs')
  actual={n[len(prefix):].split('/')[0] for n in z.namelist() if n.startswith(prefix) and n.endswith('/vasprun.xml')}
  if actual!=set(labels) or receipt['closed_stages']!=len(points):raise ValueError('Unreported or missing actual quantum stage')
  position=(package/'restart_seed_POSCAR').read_bytes();consecutive=0;proofs=[]
  for savedrow in points:
   label=savedrow['label'];relax=label!='final_static';row,proof,cont=audit_leaf(z,prefix+label+'/',position,relax,package,cfg,job)
   if any(savedrow[k]!=row[k] for k in ['XML_sha256','CONTCAR_sha256','POSCAR_sha256','INCAR_sha256','ionic_steps','point_force_accepted']) or abs(savedrow['energy_eV']-row['energy_eV'])>1e-8 or abs(savedrow['max_force_eV_A']-row['max_force_eV_A'])>1e-8 or not np.allclose(savedrow['Cauchy_tensile_GPa'],row['Cauchy_tensile_GPa'],atol=1e-8,rtol=0):raise ValueError('Actual raw derivatives/report differs')
   proofs.append(dict(label=label,**row,**proof))
   if relax:
    consecutive=consecutive+1 if row['point_force_accepted'] else 0
    if consecutive>=2 and label!=chunks[-1]:raise ValueError('Did not stop at first two force gates')
    position=cont
  if saved['index']!=point_index or not saved['requires_independent_raw_audit'] or consecutive<2 or not row['point_force_accepted'] or saved['final_parent_stage']!=chunks[-1] or saved['point']!=cfg['point'] or not saved['provisional_point_accepted'] or saved['DFT_property_admitted'] or saved['strained_cell_zero_stress_gate_applied']:raise ValueError('Independent final fixed-strain force gate failed')
 result.update(source_job=job,source_archive_receipt=receipt,new_points_raw_verified=1,raw_recovery_strain_point_accepted=True,raw_checks=proofs,final_reference=proofs[-1],point=cfg['point'],strained_cell_zero_stress_gate_applied=False,requires_explicit_mixed_source_curvature_binding=True)
 return result
if __name__=='__main__':
 p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--source-only',action='store_true');g.add_argument('--receipt',type=Path);p.add_argument('--output',type=Path,required=True);p.add_argument('--point',type=int,choices=RECOVERY_CASES,default=0);a=p.parse_args()
 if a.output.exists():raise FileExistsError('Retain earlier audits')
 report=audit(a.receipt,a.point);a.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');print(json.dumps(dict(source_only=report['source_only'],new_points_raw_verified=report['new_points_raw_verified'],raw_recovery_strain_point_accepted=report['raw_recovery_strain_point_accepted'])))
