"""Transfer the exact four-point carbonate raw archive after its Slurm metadata job closes."""
from pathlib import Path,PurePosixPath
import hashlib,json,subprocess,zipfile
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 source=json.loads((ROOT/'results/carbonate_remaining4_archive_submission_v1.json').read_bytes());job=source['metadata_job'];accounting=subprocess.check_output(['ssh','-o','BatchMode=yes','battery-server',f'sacct -j {job} -X -n -P -o JobIDRaw,State,ExitCode'],text=True)
 if not any(x.split('|')[:3]==[str(job),'COMPLETED','0:0'] for x in accounting.splitlines()):raise RuntimeError('Retain pending or failed metadata handle')
 out=ROOT/'results/carbonate_remaining4_raw_evidence'/('archive'+str(job));out.mkdir(parents=True,exist_ok=False);receipt=out/'collection_receipt.json';base='<HPC_ROOT>/sei_inverse_design/bundles/carbonate_all24_recovery_checks/'
 subprocess.run(['scp','battery-server:'+base+'archive_'+str(job)+'.json',str(receipt)],check=True);r=json.loads(receipt.read_bytes());expected=base+'carbonate_remaining4_archive'+str(job)+'.zip';request=(ROOT/source['request']).read_bytes();asked=json.loads(request)
 if r['archive']!=expected or r['metadata_job']!=str(job) or r['case']!='carbonate_finite_strain_GPU_v1' or r['licensed_payload_included'] or r['request_sha256']!=source['request_sha256']:raise ValueError('Metadata source identity differs')
 archive=out/Path(expected).name;subprocess.run(['scp','battery-server:'+expected,str(archive)],check=True)
 if archive.stat().st_size!=r['bytes'] or sha(archive.read_bytes())!=r['sha256']:raise ValueError('Transfer SHA/length differs')
 with zipfile.ZipFile(archive) as z:
  names=z.namelist()
  if len(names)!=r['files'] or len(set(names))!=len(names) or z.read('frozen_archive_request.json')!=request or sha(z.read('executed_archiver.py'))!=source['archiver_sha256']:raise ValueError('Executed archive/request differs')
  prefixes=['deployment/carbonate_finite_strain_GPU_v1/','deployment/carbonate_strain18_restart_v1/']+[row['source_work']+'/' for row in r['sources']]
  for n in names:
   p=PurePosixPath(n)
   if p.is_absolute() or '..' in p.parts or '\\' in n or ':' in n or p.name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'} or (n not in ['actual_source_accounting.txt','executed_archiver.py','frozen_archive_request.json'] and not any(n.startswith(prefix) for prefix in prefixes)):raise ValueError('Unexpected public archive member')
  for row in r['sources']:
   if {k:row[k] for k in ['index','source_job','source_alias']} not in asked['points']:raise ValueError('Foreign source point')
   for name,key in [('vasprun.xml','XML_sha256'),('CONTCAR','CONTCAR_sha256')]:
    if sha(z.read(row['source_work']+'/relax/'+name))!=row[key]:raise ValueError('Actual quantum source changed')
 r.update(local_file=archive.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True);receipt.write_text(json.dumps(r,indent=2));print(json.dumps(dict(receipt=str(receipt.relative_to(ROOT)),sources=r['sources'],scientific_properties_admitted=False)))
if __name__=='__main__':main()
