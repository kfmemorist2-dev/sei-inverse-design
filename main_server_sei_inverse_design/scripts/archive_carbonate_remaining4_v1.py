"""Slurm-only public archive of four completed carbonate strain recovery points."""
from pathlib import Path
import argparse,hashlib,json,os,zipfile
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--request',type=Path,required=True);p.add_argument('--request-sha256',required=True);a=p.parse_args()
 if not os.getenv('SLURM_JOB_ID') or not os.getenv('SLURM_JOB_NODELIST'):raise RuntimeError('Allocated metadata node required')
 data=a.request.read_bytes()
 if sha(data)!=a.request_sha256:raise ValueError('Frozen request changed')
 request=json.loads(data);case='carbonate_finite_strain_GPU_v1';package=ROOT/'deployment'/case;manifest=(package/'manifest.json').read_bytes();cfg=json.loads(manifest)
 if sha(manifest)!=request['package_manifest_sha256'] or {r['index'] for r in request['points']}!={18,20,21,22}:raise ValueError('Exact scientific source set required')
 accounting=[line.split('|') for line in request['actual_login_sacct'].splitlines()];selected=[];sources=[]
 for row in request['points']:
  if not any(v[:4]==[str(row['source_job']),row['source_alias'],'COMPLETED','0:0'] for v in accounting):raise ValueError('Actual terminal accounting differs')
  work=ROOT/'campaigns'/case/('point_'+str(row['index']).zfill(2))/('job_'+str(row['source_job']));state=json.loads((work/'status.json').read_bytes());result=json.loads((work/'point_result.json').read_bytes());leaf=work/'relax'
  if state['stage']!='strain_point_complete' or state['Slurm_job']!=str(row['source_job']) or result['index']!=row['index'] or not result['point_force_accepted'] or result['package_manifest_sha256']!=sha(manifest):raise ValueError('Actual completed source state differs')
  for name,key in [('vasprun.xml','XML_sha256'),('CONTCAR','CONTCAR_sha256')]:
   if sha((leaf/name).read_bytes())!=result[key]:raise ValueError('Closed quantum output changed')
  selected.extend(q for q in work.iterdir() if q.is_file() and q.suffix in ['.json','.py'])
  selected.extend(q for q in leaf.iterdir() if q.is_file() and q.name in {'INCAR','KPOINTS','POSCAR','CONTCAR','vasprun.xml','OUTCAR','OSZICAR','vasp.stdout','GPU_backend.json','completed.json','input_text_encoding.json','mpi_allocation.json'})
  sources.append(dict(row,source_work=work.relative_to(ROOT).as_posix(),XML_sha256=result['XML_sha256'],CONTCAR_sha256=result['CONTCAR_sha256']))
 for folder in [package,ROOT/'deployment/carbonate_strain18_restart_v1']:
  cfg2=json.loads((folder/'manifest.json').read_bytes());selected.append(folder/'manifest.json')
  for name,digest in cfg2['files'].items():
   q=folder/name
   if sha(q.read_bytes())!=digest:raise ValueError('Frozen scientific input changed')
   selected.append(q)
 dest=ROOT/'bundles/carbonate_all24_recovery_checks';dest.mkdir(parents=True,exist_ok=True);job=os.environ['SLURM_JOB_ID'];archive=dest/('carbonate_remaining4_archive'+job+'.zip')
 with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
  for q in sorted(set(selected)):z.write(q,q.relative_to(ROOT))
  z.writestr('actual_source_accounting.txt',request['actual_login_sacct']);z.writestr('executed_archiver.py',Path(__file__).read_bytes());z.writestr('frozen_archive_request.json',data)
 report=dict(case=case,metadata_job=job,sources=sources,archive=str(archive),bytes=archive.stat().st_size,sha256=sha(archive.read_bytes()),files=len(set(selected))+3,request_sha256=sha(data),licensed_payload_included=False,scientific_properties_admitted=False)
 (dest/('archive_'+job+'.json')).write_text(json.dumps(report,indent=2));print(json.dumps(report))
if __name__=='__main__':main()
