"""Collect the explicit terminal historical HSE archive with transfer checks."""
from pathlib import Path
import hashlib,json,subprocess,zipfile
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 submitted=json.loads((ROOT/'results/AgF_HSE_closed_archive_submission_v2.json').read_bytes());job=submitted['metadata_job']
 state=subprocess.check_output(['ssh','-o','BatchMode=yes','battery-server',f'sacct -j {job} -X -n -P -o JobIDRaw,State,ExitCode'],text=True)
 if not any(line.split('|')[:3]==[str(job),'COMPLETED','0:0'] for line in state.splitlines()):raise ValueError('Existing metadata archive is not complete')
 out=ROOT/'results/AgF_HSE_closed_raw_evidence'/f'archive{job}';out.mkdir(parents=True,exist_ok=False);receipt=out/'collection_receipt.json';remote='<HPC_ROOT>/sei_inverse_design/bundles/AgF_HSE_closed/'
 subprocess.run(['scp','battery-server:'+remote+f'archive_{job}.json',str(receipt)],check=True);r=json.loads(receipt.read_bytes())
 if r['source_job']!=194775 or r['metadata_job']!=str(job) or r['licensed_payload_included'] or r['archive']!=remote+f'AgF_HSE_source194775_archive{job}.zip':raise ValueError('Unexpected terminal HSE archive source')
 p=out/Path(r['archive']).name;subprocess.run(['scp','battery-server:'+r['archive'],str(p)],check=True)
 if p.stat().st_size!=r['bytes'] or sha(p.read_bytes())!=r['sha256']:raise ValueError('HSE archive transfer SHA/length differs')
 with zipfile.ZipFile(p) as z:
  if sha(z.read('executed_archiver.py'))!=submitted['script_sha256'] or len(z.namelist())!=r['files'] or len(set(z.namelist()))!=r['files'] or any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} or '..' in Path(n).parts or n.startswith('/') for n in z.namelist()):raise ValueError('Unexpected HSE archive content')
 r.update(local_file=p.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True);receipt.write_text(json.dumps(r,indent=2),encoding='utf-8');print(json.dumps(dict(receipt=str(receipt.relative_to(ROOT)),bytes=r['bytes'],transfer_verified=True,elastic_admitted=False)))
if __name__=='__main__':main()
