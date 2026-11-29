"""Reconstruct the actual closed-source lineage for isolated GPU recoveries."""
from pathlib import Path
import argparse,hashlib,importlib,json,zipfile
import numpy as np
from pymatgen.io.vasp import Incar
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def audit(material):
 module=importlib.import_module('audit_'+material+'_chunked_Level1_v1')
 old,cfg,initial,submitted=module.source_preflight()
 row=next(r for r in json.loads((ROOT/'results/node_OOM_isolated_recovery_submissions_v2.json').read_bytes())['jobs'] if r['material']==material)
 package=ROOT/row['package'];payload=(package/'manifest.json').read_bytes();new=json.loads(payload)
 if sha(payload)!=row['package_manifest_sha256']:raise ValueError('Submitted isolated manifest changed')
 for name,digest in new['files'].items():
  if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen isolated file changed: '+name)
 prior=json.loads((package/'previous_failed_closed_chunks_audit.json').read_bytes());receipt=prior['source_archive_receipt'];archive=ROOT/receipt['local_file']
 if prior['source_job']!=submitted['Slurm_job'] or new['previous_failed_job']!=submitted['Slurm_job'] or receipt['source_scheduler_state']!='FAILED' or archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256']:raise ValueError('Failed predecessor identity differs')
 for key in ['source_case','actual_XML_PAW_signature','selected_kmesh','unchanged_cutoff_eV','required_consecutive_parent_gates','force_limit_eV_A','stress_component_limit_GPa','required_GPU_binary_sha256']:
  if cfg[key]!=new[key]:raise ValueError('Scientific contract changed: '+key)
 if new['ionic_steps_per_process']!=8 or new['maximum_relaxation_processes']!=64 or new['CPU_scientific_fallback'] or new['excluded_nodes']!=['gpu03','gpu04'] or not new['exclusive_single_GPU_node_requested']:raise ValueError('Isolated recovery contract differs')
 checks=[];prefix=receipt['source_work']+'/'
 with zipfile.ZipFile(archive) as z:
  if z.read(prefix+'executed_driver.py')!=(old/('run_'+material+'_Level1_chunked_GPU_v1.py')).read_bytes():raise ValueError('Previous executed driver changed')
  rows=json.loads(z.read(prefix+'partial_result.json'))['points'];expected=9 if material=='sulfate' else 4
  if [r['label'] for r in rows]!=['relax_chunk_'+str(i).zfill(2) for i in range(1,expected+1)]:raise ValueError('Closed predecessor sequence differs')
  position=(old/'restart_seed_POSCAR').read_bytes();template=Incar.from_file(old/'template_INCAR')
  for saved in rows:
   inc=Incar(dict(template));inc.update(ENCUT=cfg['unchanged_cutoff_eV'],IBRION=2,ISIF=3,NSW=cfg['ionic_steps_per_process'])
   value,proof,atoms,cont,tree=module.audit_leaf(z,prefix+saved['label']+'/',position,inc,cfg['selected_kmesh'],cfg,submitted['Slurm_job'],True)
   if any(saved[k]!=proof[k] for k in ['XML_sha256','CONTCAR_sha256','POSCAR_sha256','INCAR_sha256','maximum_sampled_resident_KiB']) or abs(saved['energy_eV']-value['energy_eV'])>1e-7 or abs(saved['max_force_eV_A']-value['max_force_eV_A'])>1e-7 or not np.allclose(saved['stress_GPa'],value['stress_GPa'],atol=1e-7,rtol=0):raise ValueError('Previous closed derivatives differ')
   checks.append(dict(label=saved['label'],**proof));position=cont
 if position!=(package/'restart_seed_POSCAR').read_bytes() or sha(position)!=new['restart_seed_CONTCAR_sha256'] or checks[-1]['XML_sha256']!=prior['last_closed_XML_sha256']:raise ValueError('Actual last closed geometry not new seed')
 return dict(material=material,new_job=row['Slurm_job'],previous_failed_job=submitted['Slurm_job'],original_initial_scans_reaudited=True,previous_closed_chunks_reaudited=len(checks),raw_checks=checks,actual_restart_seed_sha256=sha(position),source_lineage_verified=True,new_recovery_outputs_verified=0,final_parent_admitted=False,elastic_tensor=None,ionic_conductivity_S_cm=None,analyzer_sha256=sha(Path(__file__).read_bytes()))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 if a.output.exists():raise FileExistsError('Preserve previous audit')
 r={m:audit(m) for m in ['sulfate','oxalate']};a.output.write_text(json.dumps(r,indent=2,allow_nan=False),encoding='utf-8');print(json.dumps({m:{k:v for k,v in x.items() if k!='raw_checks'} for m,x in r.items()}))
