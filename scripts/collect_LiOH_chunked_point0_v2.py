"""Collect terminal isolated recovery evidence; never admit scientific properties."""
from pathlib import Path, PurePosixPath
import argparse, hashlib, json, re, subprocess, zipfile
ROOT = Path(__file__).resolve().parents[1]
RECOVERY_CASES = {
    0: ('LiOH_soft_point0_chunked_GPU_v2', 'LiOH_soft_point0_chunked_submission_v2',
        'LiOH_chunked_recovery_v2', 'archive_LiOH_chunked_point0_v2.py'),
    4: ('LiOH_soft_point4_chunked_GPU_v1', 'LiOH_soft_point4_chunked_submission_v1',
        'LiOH_chunked_point4_recovery_v1', 'archive_LiOH_chunked_point4_v1.py'),
}
def sha(data): return hashlib.sha256(data).hexdigest()
def validate(archive, receipt, source, point_index=0):
    case, _, bundle, archiver = RECOVERY_CASES[point_index]
    remote = '<HPC_ROOT>/sei_inverse_design/bundles/'+bundle+'/'
    expected = f"{case}_source{source['Slurm_job']}_archive{source['archive_job']}.zip"
    if (receipt['material'] != source['material'] or receipt['case'] != case
        or receipt['source_job'] != source['Slurm_job']
        or str(receipt['archive_Slurm_job']) != str(source['archive_job'])
        or receipt['package_manifest_sha256'] != source['package_manifest_sha256']
        or receipt['archive'] != remote + expected
        or receipt['licensed_payload_included'] is not False
        or receipt['scientific_parent_admitted'] is not False):
        raise ValueError('Archive identity or scope mismatch')
    if archive.stat().st_size != receipt['bytes'] or sha(archive.read_bytes()) != receipt['sha256']:
        raise ValueError('Transfer length or SHA mismatch')
    with zipfile.ZipFile(archive) as z:
        names = z.namelist()
        if len(names) != receipt['files'] or len(set(names)) != len(names):
            raise ValueError('Archive member count mismatch')
        for name in names:
            p = PurePosixPath(name)
            if p.is_absolute() or '..' in p.parts or '\\' in name or ':' in name or p.name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'}:
                raise ValueError('Unsafe or licensed archive member')
            if name not in {'executed_archiver.py','source_scheduler_scontrol.txt'} and not (name.startswith('deployment/'+case+'/') or name.startswith(receipt['source_work']+'/')):
                raise ValueError('Unexpected archive scope')
        if sha(z.read('executed_archiver.py')) != sha((ROOT/'scripts'/archiver).read_bytes()):
            raise ValueError('Executed archiver differs')
        fields = dict(re.findall(r'(?:^|\s)([A-Za-z]+)=([^\s]+)', z.read('source_scheduler_scontrol.txt').decode()))
        if fields.get('JobId') != str(source['Slurm_job']) or fields.get('JobState') != receipt['source_scheduler_state'] or fields.get('JobState') not in {'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}:
            raise ValueError('Missing actual terminal source proof')
        prefix = 'deployment/'+case+'/'
        manifest = z.read(prefix+'manifest.json')
        if sha(manifest) != source['package_manifest_sha256']:
            raise ValueError('Frozen manifest differs')
        for name, digest in json.loads(manifest)['files'].items():
            if sha(z.read(prefix+name)) != digest:
                raise ValueError('Frozen package file differs: '+name)
    return True

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--point',type=int,choices=RECOVERY_CASES,default=0)
    args=parser.parse_args()
    case, submission, bundle, _ = RECOVERY_CASES[args.point]
    remote='<HPC_ROOT>/sei_inverse_design/bundles/'+bundle+'/'
    source=json.loads((ROOT/'results'/(submission+'.json')).read_bytes());source['material']='LiOH';job=source['archive_job']
    accounting=subprocess.check_output(['ssh','-o','BatchMode=yes','battery-server',f'sacct -j {job} -X -n -P -o JobIDRaw,State,ExitCode'],text=True)
    if not any(line.split('|')[:3]==[str(job),'COMPLETED','0:0'] for line in accounting.splitlines()):
        raise RuntimeError('Archive job not successfully terminal; retain existing job handle')
    out=ROOT/'results'/(bundle+'_raw_evidence')/f'archive{job}';out.mkdir(parents=True,exist_ok=True)
    receipt=out/'collection_receipt.json'
    if receipt.exists(): raise FileExistsError('Existing collection retained; inspect before retry')
    pending=out/'remote_receipt.json'
    subprocess.run(['scp','battery-server:'+remote+f'archive_{job}.json',str(pending)],check=True)
    r=json.loads(pending.read_bytes())
    expected=f"{case}_source{source['Slurm_job']}_archive{job}.zip"
    if r['archive'] != remote+expected: raise ValueError('Remote path differs')
    archive=out/expected
    subprocess.run(['scp','battery-server:'+remote+expected,str(archive)],check=True)
    validate(archive,r,source,args.point)
    r.update(local_file=archive.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True,scientific_raw_audit_pending=True)
    receipt.write_text(json.dumps(r,indent=2),encoding='utf-8');print(json.dumps(r))
if __name__=='__main__': main()
