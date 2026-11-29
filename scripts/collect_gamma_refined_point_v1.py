"""Collect one explicit terminal archive, including failed-attempt evidence."""
from pathlib import Path
import argparse, hashlib, json, re, subprocess, zipfile

ROOT=Path(__file__).resolve().parents[1]
REMOTE='<HPC_ROOT>/sei_inverse_design/'
CASE='gamma_normal_force_refinement_GPU_v1'
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('--index',required=True,type=int);args=p.parse_args()
    submitted=json.loads((ROOT/'results/gamma_refined_point_archive_submissions_v1.json').read_bytes())
    row=next(r for r in submitted['archives'] if r['index']==args.index);job=row['archive_job']
    accounting=subprocess.check_output(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','battery-server',
        f'sacct -j {job} -X -n -P -o JobIDRaw,State,ExitCode'],text=True)
    records=[r.split('|') for r in accounting.splitlines()]
    if not any(r[:3]==[str(job),'COMPLETED','0:0'] for r in records):
        raise ValueError('Existing archive has not completed; do not resubmit science')
    out=ROOT/'results/gamma_refined_point_raw_evidence'/f'point_{args.index:02d}_archive{job}'
    out.mkdir(parents=True,exist_ok=False);receipt_path=out/'collection_receipt.json'
    subprocess.run(['scp','battery-server:'+REMOTE+f'bundles/gamma_refined_point_checks/archive_{job}.json',str(receipt_path)],check=True)
    r=json.loads(receipt_path.read_bytes())
    expected=REMOTE+'bundles/gamma_refined_point_checks/'
    if r['case']!=CASE or r['index']!=args.index or r['source_array_job']!=submitted['source_array_job'] or r['archive_Slurm_job']!=str(job) or r['licensed_payload_included'] or r['package_manifest_sha256']!=submitted['package_manifest_sha256']:
        raise ValueError('Actual archive/source/package identity differs')
    if not r['archive'].startswith(expected) or not re.fullmatch(r'[A-Za-z0-9_.-]+\.zip',r['archive'][len(expected):]):
        raise ValueError('Remote archive leaves whitelisted project path')
    target=out/Path(r['archive']).name
    subprocess.run(['scp','battery-server:'+r['archive'],str(target)],check=True)
    if target.stat().st_size!=r['bytes'] or sha(target.read_bytes())!=r['sha256']:
        raise ValueError('Archive transfer length/SHA differs')
    with zipfile.ZipFile(target) as z:
        if len(z.namelist())!=r['files'] or len(set(z.namelist()))!=r['files'] or any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} or '..' in Path(n).parts or n.startswith('/') for n in z.namelist()):
            raise ValueError('Unexpected public archive members')
    r.update(local_file=target.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True)
    receipt_path.write_text(json.dumps(r,indent=2),encoding='utf-8')
    (out/'archive_scheduler_accounting.txt').write_text(accounting,encoding='utf-8')
    print(json.dumps(dict(index=args.index,source_job=r['source_job'],source_state=r['source_scheduler_state'],
                          transfer_SHA_and_length_verified=True,scientific_case_admitted=False)))

if __name__=='__main__':main()
