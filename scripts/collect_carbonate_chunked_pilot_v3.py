"""Collect carbonate pilot with scheduler, exact transfer and immutable package checks."""
from pathlib import Path,PurePosixPath
import hashlib,json,re,subprocess,zipfile
ROOT=Path(__file__).resolve().parents[1];META=195760
REMOTE='<HPC_ROOT>/sei_inverse_design/bundles/carbonate_chunked_pilot_v3/'
def sha(b):return hashlib.sha256(b).hexdigest()
def validate(archive,receipt,source):
 case=source['case'];job=source['job'];expected=REMOTE+'archive'+str(META)+'.zip'
 if receipt['source_job']!=job or receipt['metadata_job']!=META or receipt['archive']!=expected or receipt['scientific_admission'] is not False:raise ValueError('Archive identity differs')
 if archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256']:raise ValueError('Transfer size/hash differs')
 with zipfile.ZipFile(archive) as z:
  names=z.namelist()
  if len(names)!=receipt['files']+2 or len(names)!=len(set(names)):raise ValueError('Archive member count differs')
  allowed=['deployment/'+case+'/',f'campaigns/{case}/point_08/job_{job}/']
  for n in names:
   p=PurePosixPath(n)
   if p.is_absolute() or '..' in p.parts or '\\' in n or ':' in n or p.name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'}:raise ValueError('Unsafe/private member')
   if n not in ['source_scontrol.txt','executed_archiver.py'] and not any(n.startswith(prefix) for prefix in allowed):raise ValueError('Foreign scope')
  if z.read('executed_archiver.py')!=(ROOT/'scripts/archive_carbonate_chunked_pilot_v3.py').read_bytes():raise ValueError('Actual archiver changed')
  fields=dict(re.findall(r'(?:^|\s)([A-Za-z]+)=([^\s]+)',z.read('source_scontrol.txt').decode()))
  if fields.get('JobId')!=str(job) or fields.get('JobState') not in ['COMPLETED','FAILED','CANCELLED','TIMEOUT','NODE_FAIL','OUT_OF_MEMORY']:raise ValueError('Actual terminal source required')
  manifest=z.read('deployment/'+case+'/manifest.json')
  if sha(manifest).lower()!=source['package_manifest_sha256'].lower():raise ValueError('Submitted package changed')
  for n,h in json.loads(manifest)['files'].items():
   if sha(z.read('deployment/'+case+'/'+n))!=h:raise ValueError('Frozen file differs: '+n)
 return fields

def main():
 source=json.loads((ROOT/'results/carbonate_chunked_pilot_submission_v3.json').read_bytes())
 accounting=subprocess.check_output(['ssh','-o','BatchMode=yes','battery-server','sacct -j '+str(META)+' -X -n -P -o JobIDRaw,State,ExitCode'],text=True)
 if not any(line.split('|')[:3]==[str(META),'COMPLETED','0:0'] for line in accounting.splitlines()):raise RuntimeError('Retain pending/current metadata job; no collection yet')
 out=ROOT/'results/carbonate_chunked_pilot_raw_evidence_v3'/('archive'+str(META));out.mkdir(parents=True,exist_ok=False)
 pending=out/'remote_receipt.json';subprocess.run(['scp','battery-server:'+REMOTE+'receipt'+str(META)+'.json',str(pending)],check=True);r=json.loads(pending.read_bytes())
 archive=out/('archive'+str(META)+'.zip');subprocess.run(['scp','battery-server:'+REMOTE+archive.name,str(archive)],check=True);fields=validate(archive,r,source)
 r.update(local_file=archive.relative_to(ROOT).as_posix(),source_scheduler_state=fields['JobState'],transfer_SHA_and_length_verified=True,metadata_actual_accounting=accounting,scientific_raw_audit_pending=True)
 (out/'collection_receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
if __name__=='__main__':main()
