"""Audit five actual GPU HSE points before local force/free-energy diagnostics."""
from pathlib import Path
import argparse,hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from audit_alpha_buckling_ionic_relax_v1 import checkpoint
from audit_LiF_symmetry_generator_outputs import gpu_activity
from neb_raw_identity_contract import paw_signature,require_normal_gpu_termination
from recorded_input_encoding_contract import require_recorded_LF_input
from queue_dedicated_DFT_parity import charge_and_result
from vasp_runtime_precision_contract import require_actual_ediff
from gamma_mesh_contract import unshifted_gamma_mesh
from force_energy_gradient_contract import diagnose
ROOT=Path(__file__).resolve().parents[1]
CASE='AgF_HSE_energy_gradient_GPU_v1';JOB='AgF_HSE_energy_gradient_P40_v1_20261109'
def sha(b):return hashlib.sha256(b).hexdigest()
def source_preflight():
 package=ROOT/'deployment'/CASE;payload=(package/'manifest.json').read_bytes();cfg=json.loads(payload);submitted=json.loads((ROOT/'results/AgF_HSE_energy_gradient_GPU_submission_v1.json').read_bytes())
 if sha(payload)!=submitted['package_manifest_sha256']:raise ValueError('Submitted diagnostic package changed')
 for name,digest in cfg['files'].items():
  if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen diagnostic member changed')
 source_path=ROOT/cfg['metadata']['source_failed_comparison'];source=json.loads(source_path.read_bytes())
 if sha(source_path.read_bytes())!=cfg['metadata']['source_failed_comparison_sha256'] or source['all_four_nonzero_static_comparisons_passed']:raise ValueError('Expected preserved failed parity source required')
 xml=(package/'source_actual_GPU.xml').read_bytes()
 if sha(xml)!=cfg['metadata']['source_actual_GPU_XML_sha256']:raise ValueError('Actual source GPU geometry changed')
 base=read(io.BytesIO(xml),format='vasp-xml');old=ROOT/'deployment/AgF_HSE_nonzero_force_GPU_probe_v1/elastic_frame13/INCAR';old_inc=Incar.from_file(old)
 if sorted(r['amplitude_A'] for r in cfg['records'])!=[-.002,-.001,0.,.001,.002]:raise ValueError('Explicit two symmetric finite-difference radii required')
 for spec in cfg['records']:
  leaf=package/spec['folder'];atoms=read(leaf/'POSCAR',format='vasp');expected=base.positions.copy();expected[0]+=spec['amplitude_A']*np.asarray(cfg['metadata']['direction_cartesian']);_,distance=find_mic(atoms.positions-expected,base.cell,pbc=True)
  if atoms.get_chemical_symbols()!=base.get_chemical_symbols() or max(distance)>1e-7 or not np.allclose(atoms.cell.array,base.cell.array,atol=1e-8,rtol=0):raise ValueError('Prescribed finite difference seed mismatch')
  inc=Incar.from_file(leaf/'INCAR')
  if inc['EDIFF']!=1e-9 or {k:v for k,v in inc.items() if k!='EDIFF'}!={k:v for k,v in old_inc.items() if k!='EDIFF'}:raise ValueError('Unexpected source Hamiltonian/numerical change')
 return package,cfg,submitted,paw_signature(xml)
def audit(manifest=None):
 package,cfg,submitted,signature=source_preflight();checks=[];points={};entry=None
 if manifest is not None:
  entry,archive=checkpoint(manifest,JOB);prefix='queue/'+JOB+'/'
  with zipfile.ZipFile(archive) as outer:
   provenance=json.loads(outer.read(prefix+'provenance.json'));backend=json.loads(outer.read(prefix+'backend_approval.json'));state=json.loads(outer.read(prefix+'status.json'))
   if provenance['package']!=cfg or not backend['accepted'] or backend['binary_sha256']!=cfg['required_GPU_binary_sha256'] or sha(outer.read(prefix+'executed_script.py'))!=submitted['worker_sha256']:raise ValueError('Actual diagnostic GPU provenance differs')
   if state['CPU_scientific_fallback'] or state['physical_gpu']!=1 or state['GPU_UUID']!=provenance['GPU_UUID'] or provenance['environment']['CUDA_VISIBLE_DEVICES']!=provenance['GPU_UUID']:raise ValueError('Actual diagnostic GPU placement differs')
   result_name=next((prefix+n for n in ['result.json','partial_result.json'] if prefix+n in outer.namelist()),None);rows=json.loads(outer.read(result_name))['results'] if result_name else []
   for saved in rows:
    spec=next(r for r in cfg['records'] if r['endpoint']==saved['endpoint']);offset=spec['amplitude_A'];label=spec['endpoint']
    if saved['source_record']!=spec or offset in points:raise ValueError('Duplicate or foreign displacement call')
    raw_bytes=outer.read(prefix+label+'_raw.zip')
    with zipfile.ZipFile(io.BytesIO(raw_bytes)) as raw,tempfile.TemporaryDirectory() as tmp:
     if any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for n in raw.namelist()):raise ValueError('Unexpected private payload')
     leaf=Path(tmp);encoding=json.loads(raw.read('input_text_encoding.json'))
     for name in ['INCAR','POSCAR','KPOINTS']:
      b=raw.read(name);require_recorded_LF_input(name,(package/spec['folder']/name).read_bytes(),b,cfg['files'][spec['folder']+'/'+name],encoding);(leaf/name).write_bytes(b)
     xml=raw.read('vasprun.xml');(leaf/'vasprun.xml').write_bytes(xml);tree=ET.fromstring(xml)
     if sha(xml)!=saved['XML_sha256'] or sha(raw.read('CONTCAR'))!=saved['CONTCAR_sha256'] or paw_signature(xml)!=signature:raise ValueError('Actual diagnostic raw/PAW binding differs')
     require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'));q=charge_and_result(leaf);inc=Incar.from_file(leaf/'INCAR')
     def parameter(key):
      item=tree.find("parameters//i[@name='"+key+"']")
      if item is None:raise ValueError('Actual diagnostic runtime parameter missing: '+key)
      return item.text.strip()
     if parameter('GGA').upper()!='PE' or parameter('LHFCALC').upper() not in ['T','TRUE','.TRUE.'] or any(parameter(k).upper() not in ['F','FALSE','.FALSE.'] for k in ['LDAU','LSORBIT','LNONCOLLINEAR']):raise ValueError('Actual HSE Hamiltonian differs')
     for key in ['ISPIN','ISYM','ISIF','NSW','NELM','IBRION','ISMEAR']:
      if int(parameter(key))!=inc[key]:raise ValueError('Actual HSE branch differs: '+key)
     for key,value in [('ENMAX',1050),('AEXX',.25),('HFSCREEN',.2),('SIGMA',.01),('TIME',.4)]:
      if float(parameter(key))!=value:raise ValueError('Actual HSE functional/precision differs: '+key)
     require_actual_ediff(raw.read('OUTCAR'),1e-9,parameter('EDIFF'))
     if unshifted_gamma_mesh((leaf/'KPOINTS').read_text())!=[6,6,6] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=[6,6,6] or q['NELECT']!=18 or q['charge_e']!=0:raise ValueError('Actual HSE mesh/charge differs')
     steps=tree.findall('calculation')
     if len(steps)!=1 or not 0<len(steps[0].findall('scstep'))<240:raise ValueError('One actually converged static call required')
     initial=read(leaf/'POSCAR',format='vasp');actual=read(leaf/'vasprun.xml',format='vasp-xml');_,distance=find_mic(actual.positions-initial.positions,initial.cell,pbc=True)
     if actual.get_chemical_symbols()!=['Ag','F'] or max(distance)>1e-6 or not np.allclose(actual.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Frozen diagnostic geometry moved')
     free=float(steps[0].find("energy/i[@name='e_fr_energy']").text)
     if not np.isfinite([free,q['energy_eV'],*q['forces_eV_A'].flat]).all() or abs(free-saved['free_energy_eV'])>1e-8 or abs(q['energy_eV']-saved['energy_eV'])>1e-8 or not np.allclose(q['forces_eV_A'],saved['forces_eV_A'],atol=1e-8,rtol=0):raise ValueError('Actual diagnostic energy/force report differs')
     activity=gpu_activity(json.loads(outer.read(prefix+label+'_GPU_use.json')),provenance['GPU_UUID']);text=raw.read('vasp.stdout').decode(errors='replace');kernels=[]
     for block in re.split(r'(?m)^(?=/[^\n]+\.f90\s*$)',text):
      header=block.splitlines()[0] if block.splitlines() else ''
      if re.search(r'/fock[^/]*\.f90\s*$',header,re.I):
       n=sum(int(v.replace(',','')) for v in re.findall(r'kernel launched ([\d,]+) times',block))
       if n>0:kernels.append(dict(source_filename=header.rsplit('/',1)[-1],kernel_launches=n))
     if not kernels:raise ValueError('Actual source-labelled Fock device kernels absent')
     points[offset]=dict(free_energy_eV=free,energy_eV=q['energy_eV'],forces_eV_A=q['forces_eV_A'].tolist())
     checks.append(dict(endpoint=label,amplitude_A=offset,XML_sha256=sha(xml),raw_archive_sha256=sha(raw_bytes),actual_GPU_activity=activity,Fock_profiled_GPU_kernels=kernels,free_energy_eV=free,energy_eV=q['energy_eV'],E0_minus_F_abs_eV_atom=abs(q['energy_eV']-free)/2,all_SCF_steps_verified=True))
 complete=len(points)==5;diagnostic=diagnose(points,direction=cfg['metadata']['direction_cartesian'],limit=cfg['metadata']['force_gradient_absolute_limit_eV_A']) if complete else None
 return dict(job=JOB,source_only=manifest is None,source_checkpoint=entry,package_manifest_sha256=sha((package/'manifest.json').read_bytes()),all_five_frozen_source_points_verified=True,actual_GPU_points_verified=len(points),all_five_points_closed=complete,raw_checks=checks,free_energy_force_diagnostic=diagnostic,previous_CPU_GPU_parity_gate_overridden=False,native_HSE_workflow_certified=False,full_backend_or_elasticity_certified=False,analyzer_sha256=sha(Path(__file__).read_bytes()))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--manifest',type=Path);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 if a.output.exists():raise ValueError('Do not overwrite previous evidence')
 r=audit(a.manifest);a.output.write_text(json.dumps(r,indent=2,allow_nan=False),encoding='utf-8');a.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes());print(json.dumps(dict(output=str(a.output),actual_GPU_points=r['actual_GPU_points_verified'],all_five_closed=r['all_five_points_closed'],native_HSE_certified=False)))
