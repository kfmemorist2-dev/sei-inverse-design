"""Submit only metadata archival, or collect its terminal public artifact."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,re,subprocess,tempfile,zipfile

ROOT=Path(__file__).resolve().parents[1]
REMOTE='<HPC_ROOT>/sei_inverse_design/'
def sha(data):return hashlib.sha256(data).hexdigest()
def ssh(command):return subprocess.check_output(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','battery-server',command],text=True)

def main():
    p=argparse.ArgumentParser();group=p.add_mutually_exclusive_group(required=True);group.add_argument('--submit',action='store_true');group.add_argument('--collect',action='store_true');args=p.parse_args()
    source=json.loads((ROOT/'results/sulfate_Level1_chunked_GPU_submission_v1.json').read_bytes())
    package=ROOT/source['package'];manifest=(package/'manifest.json').read_bytes()
    if sha(manifest)!=source['package_manifest_sha256']:raise ValueError('Submitted scientific package differs')
    receipt_path=ROOT/'results/sulfate_chunked_Level1_terminal_archive_submission_v1.json'
    if args.submit:
        if receipt_path.exists():raise ValueError('Archive already submitted; inspect its registered handle')
        hashes={}
        for name in ['archive_sulfate_chunked_Level1_v1.py','archive_sulfate_chunked_Level1_v1.sbatch']:
            hashes[name]=sha((ROOT/'scripts'/name).read_bytes())
            subprocess.run(['scp',str(ROOT/'scripts'/name),'battery-server:'+REMOTE+'scripts/'+name],check=True)
            with tempfile.TemporaryDirectory() as tmp:
                target=Path(tmp)/name;subprocess.run(['scp','battery-server:'+REMOTE+'scripts/'+name,str(target)],check=True)
                if sha(target.read_bytes())!=hashes[name]:raise ValueError('Remote script readback differs')
        ssh('bash -n '+REMOTE+'scripts/archive_sulfate_chunked_Level1_v1.sbatch')
        job=source['Slurm_job'];value=ssh(f'sbatch --parsable --dependency=afterany:{job} {REMOTE}scripts/archive_sulfate_chunked_Level1_v1.sbatch {job} {sha(manifest)}').strip()
        if not re.fullmatch(r'[1-9][0-9]*(?:;[A-Za-z0-9_.-]+)?',value):raise ValueError('Unexpected sbatch response; inspect before retry')
        receipt=dict(source_GPU_job=job,metadata_archive_job=int(value.split(';')[0]),dependency='afterany:'+str(job),package_manifest_sha256=sha(manifest),scripts_sha256=hashes,scientific_GPU_job_resubmitted=False,utc=datetime.now(timezone.utc).isoformat())
        receipt_path.write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt));return
    submitted=json.loads(receipt_path.read_bytes());job=submitted['metadata_archive_job']
    accounting=ssh(f'sacct -j {job} -X -n -P -o JobIDRaw,State,ExitCode')
    if not any(line.split('|')[:3]==[str(job),'COMPLETED','0:0'] for line in accounting.splitlines()):raise ValueError('Existing archive is not completed')
    out=ROOT/'results/sulfate_chunked_Level1_raw_evidence'/f'job_{source["Slurm_job"]}_archive{job}';out.mkdir(parents=True,exist_ok=False)
    target=out/'collection_receipt.json'
    subprocess.run(['scp','battery-server:'+REMOTE+f'bundles/sulfate_chunked_Level1/archive_{job}.json',str(target)],check=True)
    r=json.loads(target.read_bytes());expected=REMOTE+'bundles/sulfate_chunked_Level1/'
    if r['source_job']!=source['Slurm_job'] or r['archive_Slurm_job']!=str(job) or r['package_manifest_sha256']!=sha(manifest) or r['licensed_payload_included'] or r['case']!='sulfate_Level1_chunked_GPU_v1':raise ValueError('Terminal archive source identity differs')
    if not r['archive'].startswith(expected) or not re.fullmatch(r'[A-Za-z0-9_.-]+\.zip',r['archive'][len(expected):]):raise ValueError('Remote archive path differs')
    archive=out/Path(r['archive']).name;subprocess.run(['scp','battery-server:'+r['archive'],str(archive)],check=True)
    if archive.stat().st_size!=r['bytes'] or sha(archive.read_bytes())!=r['sha256']:raise ValueError('Archive transfer length/SHA differs')
    with zipfile.ZipFile(archive) as z:
        if len(z.namelist())!=r['files'] or len(set(z.namelist()))!=r['files'] or any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} or '..' in Path(n).parts or n.startswith('/') for n in z.namelist()):raise ValueError('Unexpected public archive members')
    r.update(local_file=archive.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True)
    target.write_text(json.dumps(r,indent=2));(out/'archive_scheduler_accounting.txt').write_text(accounting)
    print(json.dumps(dict(source_job=r['source_job'],source_stage=r['source_stage'],transfer_SHA_and_length_verified=True,scientific_case_admitted=False)))

if __name__=='__main__':main()
