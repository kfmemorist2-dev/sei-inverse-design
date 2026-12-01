"""Recover one failed LiOH strain point with fresh bounded GPU processes."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,os,shutil,socket,tarfile,sys
import numpy as np
from ase.io import read
from pymatgen.io.vasp import Incar
from run_bulk_pilot import run
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from profiled_GPU_run import run_profiled
from vasp_runtime_precision_contract import require_actual_ediff
import xml.etree.ElementTree as ET
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
 tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(v,indent=2,allow_nan=False));tmp.replace(p)
def main():
 if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES') or not os.getenv('SEI_VASP_GPU_APPROVAL'):raise RuntimeError('Allocated approved GPU required')
 package=Path(__file__).resolve().parent;cfg=json.loads((package/'manifest.json').read_bytes())
 for name,digest in cfg['files'].items():
  if sha(package/name)!=digest:raise ValueError('Frozen recovery file changed: '+name)
 parser=argparse.ArgumentParser();parser.add_argument('--index',type=int,default=int(os.environ['SLURM_ARRAY_TASK_ID']));args=parser.parse_args()
 if args.index not in cfg['refinement_indices']:raise ValueError('Unregistered point')
 point_config=cfg['points'][args.index];source=ROOT/point_config['source_closed_work']
 if sha(source/'final_static/CONTCAR')!=point_config['source_CONTCAR_sha256'] or sha(source/'final_static/vasprun.xml')!=point_config['source_XML_sha256']:raise ValueError('Actual closed source differs')
 initial=read(package/'parent_POSCAR',format='vasp');seed=read(package/point_config['POSCAR_file'],format='vasp')
 if not np.allclose(initial.cell.array@np.array(point_config['deformation_gradient']).T,seed.cell.array,atol=1e-7,rtol=0) or initial.get_chemical_symbols()!=seed.get_chemical_symbols():raise ValueError('Prescribed strain/source seed differs')
 approval=json.loads(Path(os.environ['SEI_VASP_GPU_APPROVAL']).read_bytes());binary=Path(approval['binary'])
 if not approval['accepted'] or approval['binary_sha256']!=cfg['required_binary_sha256'] or sha(binary)!=cfg['required_binary_sha256']:raise ValueError('Approved GPU binary differs')
 work=ROOT/'campaigns'/cfg['case']/('point_'+str(args.index).zfill(2))/('job_'+os.environ['SLURM_JOB_ID']);work.mkdir(parents=True,exist_ok=False)
 state=dict(stage='private_PAW_preflight',Slurm_job=os.environ['SLURM_JOB_ID'],hostname=socket.gethostname(),package_manifest_sha256=sha(package/'manifest.json'),CPU_fallback_allowed=False,DFT_property_admitted=False)
 save(work/'status.json',state);save(work/'frozen_manifest.json',cfg);shutil.copy2(Path(__file__),work/'executed_driver.py')
 try:
  pieces=[]
  with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as archive:
   for row in cfg['expected_PAW_metadata']:
    data=archive.extractfile(row['species']+'/POTCAR').read()
    if hashlib.sha256(data).hexdigest()!=row['sha256']:raise ValueError('Private PAW component differs')
    pieces.append(data)
  paw=work/'POTCAR';paw.write_bytes(b''.join(pieces))
  if sha(paw)!=cfg['expected_PAW_sha256']:raise ValueError('Actual combined PAW differs')
  save(work/'provenance.json',dict(PAW_sha256=sha(paw),source_geometry_only=True,source_quantum_labels_reused=False,source_closed_job=point_config['source_closed_work'],seed_sha256=point_config['source_CONTCAR_sha256'],point=point_config,package_manifest_sha256=sha(package/'manifest.json'),binary_sha256=sha(binary)))
  template=Incar.from_file(package/'template_INCAR');rows=[]
  def point(label,position,relax):
   leaf=work/label;leaf.mkdir();inc=Incar(dict(template));inc.update(NSW=8 if relax else 0,IBRION=2 if relax else -1,ISIF=2);inc.write_file(leaf/'INCAR');shutil.copy2(package/'KPOINTS',leaf/'KPOINTS')
   state.update(stage='actual_GPU_'+label);save(work/'status.json',state);values=run_profiled(leaf,position,paw,binary)
   xml=(leaf/'vasprun.xml').read_bytes();require_same_paw(xml,cfg['actual_PAW_signature']);require_normal_gpu_termination((leaf/'OUTCAR').read_bytes(),(leaf/'vasp.stdout').read_bytes());tree=ET.fromstring(xml)
   ediff=tree.find("parameters//i[@name='EDIFF']").text.strip();require_actual_ediff((leaf/'OUTCAR').read_bytes(),1e-9,ediff)
   q=charge_and_result(leaf);atoms=read(leaf/'vasprun.xml',format='vasp-xml');steps=tree.findall('calculation')
   if q['charge_e']!=0 or q['NELECT']!=cfg['NELECT'] or len(atoms)!=cfg['atoms'] or atoms.get_chemical_symbols()!=seed.get_chemical_symbols() or not np.allclose(atoms.cell.array,seed.cell.array,atol=1e-7,rtol=0):raise ValueError('Actual model or prescribed cell changed')
   if any(not 0<len(step.findall('scstep'))<int(template['NELM']) for step in steps):raise ValueError('Actual SCF convergence failed')
   if not 1<=len(steps)<=8 or (not relax and len(steps)!=1):raise ValueError('Fresh process ionic bound differs')
   force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max());stress=-q['stress_VASP_kbar']*.1
   if not np.isfinite(force) or not np.isfinite(stress).all() or not np.isfinite(q['energy_eV']):raise ValueError('Invalid derivatives')
   continuation=read(leaf/'CONTCAR',format='vasp')
   if continuation.get_chemical_symbols()!=seed.get_chemical_symbols() or not np.isfinite(continuation.positions).all() or not np.allclose(continuation.cell.array,seed.cell.array,atol=1e-7,rtol=0):raise ValueError('Continuation geometry invalid')
   row=dict(label=label,energy_eV=q['energy_eV'],max_force_eV_A=force,Cauchy_tensile_GPa=stress.tolist(),ionic_steps=len(steps),XML_sha256=sha(leaf/'vasprun.xml'),CONTCAR_sha256=sha(leaf/'CONTCAR'),POSCAR_sha256=sha(leaf/'POSCAR'),INCAR_sha256=sha(leaf/'INCAR'),point_force_accepted=force<=cfg['force_limit_eV_A'])
   rows.append(row);save(work/'partial_result.json',dict(points=rows));return row,leaf/'CONTCAR'
  restart=cfg['restart_sources'][str(args.index)]
  position=package/restart['POSCAR_file']
  if sha(position)!=restart['restart_seed_sha256']:raise ValueError('Audited restart seed changed')
  restart_atoms=read(position,format='vasp')
  if restart_atoms.get_chemical_symbols()!=seed.get_chemical_symbols() or not np.allclose(restart_atoms.cell.array,seed.cell.array,atol=1e-7,rtol=0):raise ValueError('Restart fixed cell differs')
  save(work/'restart_source.json',restart)
  consecutive=0
  for index in range(cfg['maximum_relaxation_processes']):
   row,position=point('relax_chunk_'+str(index+1).zfill(2),position,True);consecutive=consecutive+1 if row['point_force_accepted'] else 0
   if consecutive>=2:break
  else:
   state.update(stage='requires_further_relaxation',closed_chunks=len(rows));save(work/'status.json',state);return
  last=row['label'];final,_=point('final_static',position,False)
  save(work/'result.json',dict(index=args.index,point=point_config,points=rows,final_parent_stage=last,provisional_point_accepted=final['point_force_accepted'],requires_independent_raw_audit=True,strained_cell_zero_stress_gate_applied=False,DFT_property_admitted=False))
  state.update(stage='closed_point_requires_raw_audit' if final['point_force_accepted'] else 'closed_point_requires_numerical_review');save(work/'status.json',state)
 except Exception as exc:
  state.update(stage='failed_requires_review',error=str(exc));save(work/'status.json',state);raise
if __name__=='__main__':main()
