"""Slurm metadata archive for either isolated GPU recovery, including failures."""
from pathlib import Path
import argparse,os,re,json,hashlib,subprocess,zipfile
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--material',choices=['sulfate','oxalate'],required=True);p.add_argument('--source-job',type=int,required=True);p.add_argument('--manifest-sha256',required=True);a=p.parse_args()
 if not os.getenv('SLURM_JOB_ID') or not os.getenv('SLURM_JOB_NODELIST'):raise RuntimeError('Slurm metadata node required')
 case='oxalate_Level1_closed_restart_GPU_v3';package=ROOT/'deployment'/case;cfg=json.loads((package/'manifest.json').read_bytes())
 if sha(package/'manifest.json')!=a.manifest_sha256:raise ValueError('Source frozen manifest changed')
 scheduler=subprocess.check_output(['scontrol','show','job',str(a.source_job),'-o'],universal_newlines=True);fields=dict(re.findall(r'(?:^|\s)([A-Za-z]+)=([^\s]+)',scheduler))
 if fields.get('JobId')!=str(a.source_job) or fields.get('JobState') not in ['COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED']:raise ValueError('Actual terminal scientific job required')
 work=ROOT/'campaigns'/case/cfg['source_case']['case']/('job_'+str(a.source_job));selected=[];state={};points=[]
 if work.exists():
  selected.extend(q for q in work.iterdir() if q.is_file() and q.suffix in ['.json','.py'])
  if (work/'status.json').exists():state=json.loads((work/'status.json').read_bytes())
  if (work/'partial_result.json').exists():points=json.loads((work/'partial_result.json').read_bytes())['points']
  for leaf in work.iterdir():
   if leaf.is_dir() and re.fullmatch(r'relax_chunk_[0-9]{2}|final_static|final_cutoff_control|final_kpoint_control',leaf.name):
    selected.extend(q for q in leaf.iterdir() if q.is_file() and q.name in {'INCAR','POSCAR','KPOINTS','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout','completed.json','GPU_backend.json','resident_memory_samples.json','input_text_encoding.json'})
  for row in points:
   leaf=work/row['label']
   if sha(leaf/'vasprun.xml')!=row['XML_sha256'] or sha(leaf/'CONTCAR')!=row['CONTCAR_sha256']:raise ValueError('Declared closed source quantum output changed')
 for name,digest in cfg['files'].items():
  if sha(package/name)!=digest:raise ValueError('Source input/helper changed')
  selected.append(package/name)
 selected.append(package/'manifest.json');dest=ROOT/'bundles/oxalate_closed_restart_v3';dest.mkdir(parents=True,exist_ok=True);job=os.environ['SLURM_JOB_ID'];archive=dest/f'{case}_source{a.source_job}_archive{job}.zip'
 with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
  for q in sorted(set(selected)):z.write(q,q.relative_to(ROOT))
  z.writestr('source_scheduler_scontrol.txt',scheduler);z.writestr('executed_archiver.py',Path(__file__).read_bytes())
 r=dict(material=a.material,case=case,source_job=a.source_job,source_scheduler_state=fields['JobState'],source_work=work.relative_to(ROOT).as_posix(),source_stage=state.get('stage','no_status_written'),archive_Slurm_job=job,archive=str(archive),bytes=archive.stat().st_size,sha256=sha(archive),files=len(set(selected))+2,closed_stages=len(points),package_manifest_sha256=a.manifest_sha256,licensed_payload_included=False,scientific_parent_admitted=False)
 (dest/f'archive_{job}.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
if __name__=='__main__':main()
