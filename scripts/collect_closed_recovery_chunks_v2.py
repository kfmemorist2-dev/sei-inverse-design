"""Collect one Slurm snapshot of closed recovery chunks, never live leaves."""
from pathlib import Path
import hashlib,json,re,subprocess,zipfile
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 source=json.loads((ROOT/'results/closed_recovery_chunks_archive_submission_v2.json').read_bytes());job=source['metadata_job']
 accounting=subprocess.check_output(['ssh','-o','BatchMode=yes','battery-server',f'sacct -j {job} -X -n -P -o JobIDRaw,State,ExitCode'],text=True)
 if not any(line.split('|')[:3]==[str(job),'COMPLETED','0:0'] for line in accounting.splitlines()):raise ValueError('Specific metadata snapshot not complete; retain its existing handle')
 out=ROOT/'results/closed_recovery_chunks_raw_evidence'/f'archive{job}';out.mkdir(parents=True,exist_ok=True);receipt=out/'collection_receipt.json';remote='<HPC_ROOT>/sei_inverse_design/bundles/chunked_closed_snapshots/'
 if receipt.exists() and json.loads(receipt.read_bytes()).get('transfer_SHA_and_length_verified'):raise ValueError('Existing verified collection must not be overwritten')
 subprocess.run(['scp','battery-server:'+remote+f'archive_{job}.json',str(receipt)],check=True);r=json.loads(receipt.read_bytes())
 if r['metadata_Slurm_job']!=str(job) or r['licensed_payload_included'] or r['active_outputs_included'] or {p['source_job'] for p in r['sources']}!=set(source['source_jobs']):raise ValueError('Snapshot source/scope differs')
 if not r['archive'].startswith(remote) or not re.fullmatch(r'closed_chunks_archive[0-9]+.zip',r['archive'][len(remote):]):raise ValueError('Unexpected snapshot path')
 archive=out/Path(r['archive']).name;subprocess.run(['scp','battery-server:'+r['archive'],str(archive)],check=True)
 if archive.stat().st_size!=r['bytes'] or sha(archive.read_bytes())!=r['sha256']:raise ValueError('Snapshot transfer SHA/length differs')
 with zipfile.ZipFile(archive) as z:
  if sha(z.read('executed_archiver.py'))!=source['script_sha256'] or len(z.namelist())!=r['files'] or len(set(z.namelist()))!=r['files'] or any(Path(n).name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'} or '..' in Path(n).parts or n.startswith('/') for n in z.namelist()):raise ValueError('Unexpected snapshot payload')
 r.update(local_file=archive.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True);receipt.write_text(json.dumps(r,indent=2),encoding='utf-8');print(json.dumps(dict(receipt=str(receipt.relative_to(ROOT)),sources=r['sources'])))
if __name__=='__main__':main()
