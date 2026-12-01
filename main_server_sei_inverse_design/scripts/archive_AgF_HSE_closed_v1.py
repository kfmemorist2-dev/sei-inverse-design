"""Slurm metadata archive of the terminal historical AgF HSE calculation."""
from pathlib import Path
import os,json,hashlib,subprocess,zipfile,re
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 if not os.getenv('SLURM_JOB_ID') or not os.getenv('SLURM_JOB_NODELIST'):raise RuntimeError('Slurm node required')
 scheduler=subprocess.check_output(['sacct','-j','194775','-X','-n','-P','-o','JobIDRaw,State,ExitCode'],universal_newlines=True)
 if not any(line.split('|')[:3]==['194775','COMPLETED','0:0'] for line in scheduler.splitlines()):raise ValueError('Actual completed source required')
 work=ROOT/'campaigns/hybrid_mechanics_v1/AgF';selected={}
 for name in ['status.json','result.json','provenance.json']:selected[(work/name).relative_to(ROOT).as_posix()]=(work/name).read_bytes()
 stages=[]
 for stage in ['relax','elastic','elastic_halfstep']:
  leaf=work/stage
  if not (leaf/'completed.json').exists():raise ValueError('Closed stage marker required')
  for name in ['POSCAR','INCAR','KPOINTS','CONTCAR','vasprun.xml','OUTCAR','OSZICAR','vasp.stdout','completed.json','mpi_allocation.json','GPU_backend.json','input_text_encoding.json']:
   p=leaf/name
   if p.exists():selected[p.relative_to(ROOT).as_posix()]=p.read_bytes()
  stages.append(dict(stage=stage,XML_sha256=sha((leaf/'vasprun.xml').read_bytes()),OUTCAR_sha256=sha((leaf/'OUTCAR').read_bytes())))
 dest=ROOT/'bundles/AgF_HSE_closed';dest.mkdir(parents=True,exist_ok=True);job=os.environ['SLURM_JOB_ID'];archive=dest/f'AgF_HSE_source194775_archive{job}.zip'
 with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
  for name,b in selected.items():z.writestr(name,b)
  z.writestr('source_scheduler_sacct.txt',scheduler);z.writestr('executed_archiver.py',Path(__file__).read_bytes())
 r=dict(source_job=194775,metadata_job=job,archive=str(archive),bytes=archive.stat().st_size,sha256=sha(archive.read_bytes()),files=len(selected)+2,stages=stages,licensed_payload_included=False,new_scientific_DFT_performed=False,elastic_properties_admitted=False)
 (dest/f'archive_{job}.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
if __name__=='__main__':main()
