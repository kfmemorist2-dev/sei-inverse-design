"""Reaudit only four closed chunks from a genuinely failed oxalate GPU run."""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np
from pymatgen.io.vasp import Incar
from pymatgen.io.ase import AseAtomsAdaptor
import audit_sulfate_chunked_Level1_v1 as original
from sulfate_motif_contract import screen_sulfate_motif
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 package,config,prior,submitted=original.source_preflight();receipt_path=ROOT/'results/sulfate_chunked_Level1_raw_evidence/job_195577_archive195578/collection_receipt.json';receipt=json.loads(receipt_path.read_bytes());archive=ROOT/receipt['local_file'];job=submitted['Slurm_job'];prefix=receipt['source_work']+'/'
 if job!=195577 or receipt['source_job']!=job or receipt['source_scheduler_state']!='FAILED' or receipt['source_stage']!='failed_requires_review' or not receipt['transfer_SHA_and_length_verified'] or archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256']:raise ValueError('Actual failed terminal recovery archive required')
 out=ROOT/'results/sulfate_job195577_closed_chunk_raw_audit_v1';out.mkdir(exist_ok=False);checks=[]
 with zipfile.ZipFile(archive) as z:
  if z.read('source_scheduler_scontrol.txt').decode().find('JobState=FAILED')<0:raise ValueError('Actual scheduler failed proof absent')
  if z.read(prefix+'executed_driver.py')!=(package/'run_sulfate_Level1_chunked_GPU_v1.py').read_bytes():raise ValueError('Actual executed recovery driver differs')
  state=json.loads(z.read(prefix+'status.json'));rows=json.loads(z.read(prefix+'partial_result.json'))['points'];position=(package/'restart_seed_POSCAR').read_bytes();template=Incar.from_file(package/'template_INCAR')
  if [r['label'] for r in rows]!=['relax_chunk_'+str(i).zfill(2) for i in range(1,10)]:raise ValueError('Exactly nine actual sequential closed chunks required')
  for saved in rows:
   label=saved['label'];inc=Incar(dict(template));inc.update(ENCUT=950,IBRION=2,ISIF=3,NSW=8)
   value,proof,atoms,cont,tree=original.audit_leaf(z,prefix+label+'/',position,inc,config['selected_kmesh'],config,job,True)
   if any(saved[k]!=proof[k] for k in ['XML_sha256','CONTCAR_sha256','POSCAR_sha256','INCAR_sha256','maximum_sampled_resident_KiB']) or abs(value['energy_eV']-saved['energy_eV'])>1e-7 or abs(value['max_force_eV_A']-saved['max_force_eV_A'])>1e-7 or not np.allclose(value['stress_GPa'],saved['stress_GPa'],atol=1e-7,rtol=0):raise ValueError('Actual closed output/report binding differs')
   checks.append(dict(label=label,**proof,energy_eV=value['energy_eV'],evaluated_geometry_oxalate_motif_passed=screen_sulfate_motif(AseAtomsAdaptor.get_structure(atoms))['geometric_motif_passed']));position=cont
  failed_memory=json.loads(z.read(prefix+'relax_chunk_10/resident_memory_samples.json'))
  (out/'last_closed_CONTCAR').write_bytes(position)
  r=dict(source_job=job,source_terminal_failed_independently_verified=True,source_archive_receipt=receipt,actual_closed_chunks_raw_verified=9,raw_checks=checks,last_closed_label='relax_chunk_09',last_closed_CONTCAR_sha256=sha(position),last_closed_XML_sha256=checks[-1]['XML_sha256'],failed_chunk_not_admitted=True,failed_chunk_maximum_sampled_single_process_RSS_KiB=max(v['VmRSS_KiB'] for v in failed_memory),actual_source_error=state['error'],OOM_root_cause_proven=False,final_parent_admitted=False,restart_CONTCAR_geometry_only=True,original_five_initial_scans_reaudited=True,original_initial_scan_audit_sha256=config['source_closed_stages_audit_sha256'],analyzer_sha256=sha(Path(__file__).read_bytes()))
 (out/'analysis.json').write_text(json.dumps(r,indent=2,allow_nan=False),encoding='utf-8');(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes());print(json.dumps(dict(output=str(out.relative_to(ROOT)),closed_chunks_raw_verified=9,restart_seed_sha256=sha(position),failed_chunk_admitted=False)))
if __name__=='__main__':main()
