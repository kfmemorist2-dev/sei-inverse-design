"""Slurm metadata snapshot: archive only immutable, completed recovery chunks."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,os,re,subprocess,zipfile
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 if not os.getenv('SLURM_JOB_ID') or not os.getenv('SLURM_JOB_NODELIST'):raise RuntimeError('Slurm metadata allocation required')
 selected={};reports=[]
 request_bytes=(ROOT/'scripts/closed_recovery_snapshot_request_v2.json').read_bytes()
 if sha(request_bytes)!='fe4c972173fbf9df1aa04be652a2889d0759c53bd3370c3db843dde47ab635b6':raise ValueError('Frozen metadata source request changed')
 request=json.loads(request_bytes)
 for material in ['oxalate','sulfate']:
  receipt=next(r['receipt'] for r in request['sources'] if r['material']==material);job=receipt['Slurm_job'];package=ROOT/receipt['package'];manifest=(package/'manifest.json').read_bytes();config=json.loads(manifest)
  if sha(manifest)!=receipt['package_manifest_sha256']:raise ValueError('Submitted package changed')
  for name,digest in config['files'].items():
   if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen helper/input changed')
  scheduler=subprocess.check_output(['scontrol','show','job',str(job),'-o'],universal_newlines=True)
  if not re.search(r'(?:^|\s)JobId='+str(job)+r'(?:\s|$)',scheduler):raise ValueError('Scheduler source identity changed')
  work=ROOT/'campaigns'/package.name/config['source_case']['case']/f'job_{job}';prefix=work.relative_to(ROOT).as_posix()+'/'
  partial=json.loads((work/'partial_result.json').read_bytes());rows=[r for r in partial['points'] if re.fullmatch(r'relax_chunk_[0-9]{2}',r['label'])]
  if not rows or [r['label'] for r in rows]!=['relax_chunk_'+str(i+1).zfill(2) for i in range(len(rows))]:raise ValueError('Sequential actually closed chunks required')
  for row in rows:
   leaf=work/row['label']
   if not (leaf/'completed.json').exists() or sha((leaf/'vasprun.xml').read_bytes())!=row['XML_sha256'] or sha((leaf/'CONTCAR').read_bytes())!=row['CONTCAR_sha256']:raise ValueError('Closed chunk hash/marker differs')
   for name in ['POSCAR','INCAR','KPOINTS','CONTCAR','vasprun.xml','OUTCAR','OSZICAR','vasp.stdout','completed.json','GPU_backend.json','resident_memory_samples.json','input_text_encoding.json']:
    p=leaf/name
    if p.exists():selected[p.relative_to(ROOT).as_posix()]=p.read_bytes()
  for name in ['provenance.json','executed_driver.py','frozen_manifest.json']:selected[prefix+name]=(work/name).read_bytes()
  selected[prefix+'captured_closed_chunks.json']=json.dumps(dict(points=rows),indent=2).encode();selected[prefix+'scheduler_at_capture.txt']=scheduler.encode()
  selected[(package/'manifest.json').relative_to(ROOT).as_posix()]=manifest
  reports.append(dict(material=material,source_job=job,source_work=work.relative_to(ROOT).as_posix(),closed_chunks=len(rows),package_manifest_sha256=sha(manifest),active_leaf_included=False))
 dest=ROOT/'bundles/chunked_closed_snapshots';dest.mkdir(exist_ok=True,parents=True);job=os.environ['SLURM_JOB_ID'];archive=dest/f'closed_chunks_archive{job}.zip'
 with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
  for name,b in selected.items():z.writestr(name,b)
  z.writestr('executed_archiver.py',Path(__file__).read_bytes())
 result=dict(archive=str(archive),bytes=archive.stat().st_size,sha256=sha(archive.read_bytes()),files=len(selected)+1,sources=reports,metadata_Slurm_job=job,licensed_payload_included=False,active_outputs_included=False,scientific_parent_admitted=False,utc=datetime.now(timezone.utc).isoformat())
 (dest/f'archive_{job}.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
if __name__=='__main__':main()
