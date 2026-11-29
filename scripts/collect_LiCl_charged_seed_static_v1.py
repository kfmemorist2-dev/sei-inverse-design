"""Collect the registered terminal archive without resubmitting any GPU work."""
from pathlib import Path
import argparse,json,re,subprocess,zipfile
from audit_LiCl_charged_seed_static_v1 import ROOT,sha,audit
REMOTE='<HPC_ROOT>/sei_inverse_design/'

def main():
    p=argparse.ArgumentParser();p.add_argument('--archive-job',required=True);args=p.parse_args()
    if not re.fullmatch('[1-9][0-9]*',args.archive_job):raise ValueError('Actual decimal archive identity required')
    submission=json.loads((ROOT/'results/LiCl_charged_seed_static_terminal_archive_submission.json').read_bytes());source=submission['source_GPU_job']
    if int(args.archive_job)!=submission['archive_Slurm_job']:raise ValueError('Archive job is not registered')
    scheduler=subprocess.check_output(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','battery-server',f'sacct -j {source},{args.archive_job} --format=JobIDRaw,State,ExitCode,NodeList -n -P'],text=True)
    rows={v[0]:v for line in scheduler.splitlines() if len(v:=line.split('|'))>=4}
    if rows.get(args.archive_job,[])[1:3]!=['COMPLETED','0:0']:raise ValueError('Archive still unclosed; retain the existing live handle')
    if str(source) not in rows or rows[str(source)][1] in ['PENDING','RUNNING','COMPLETING']:raise ValueError('Source is not confirmed terminal')
    out=ROOT/'results/LiCl_charged_seed_static_raw_audits'/('job_'+str(source));out.mkdir(parents=True,exist_ok=False)
    receipt_path=out/'collection_receipt.json'
    subprocess.run(['scp','battery-server:'+REMOTE+'bundles/charged_seed_static_cases/archive_'+args.archive_job+'.json',str(receipt_path)],check=True)
    receipt=json.loads(receipt_path.read_bytes())
    if receipt['source_job']!=source or receipt['case']!='LiCl_COD9008665' or receipt['archive_Slurm_job']!=args.archive_job or receipt['licensed_payload_included']:raise ValueError('Actual charged archive identity differs')
    if not receipt['archive'].startswith(REMOTE+'bundles/charged_seed_static_cases/') or '..' in Path(receipt['archive']).parts:raise ValueError('Archive leaves public project directory')
    target=out/Path(receipt['archive']).name;subprocess.run(['scp','battery-server:'+receipt['archive'],str(target)],check=True)
    if target.stat().st_size!=receipt['bytes'] or sha(target.read_bytes())!=receipt['sha256']:raise ValueError('Transfer length/SHA differs')
    with zipfile.ZipFile(target) as z:
        if len(z.namelist())!=receipt['files'] or any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for n in z.namelist()):raise ValueError('Unexpected public archive payload')
    receipt.update(local_file=target.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True)
    receipt_path.write_text(json.dumps(receipt,indent=2),encoding='utf-8');(out/'scheduler_accounting.txt').write_text(scheduler,encoding='utf-8')
    if receipt['source_scheduler_state']=='COMPLETED':
        report=audit(receipt_path);(out/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
        (out/'analysis.executed_analyzer.py').write_bytes((ROOT/'scripts/audit_LiCl_charged_seed_static_v1.py').read_bytes())
        print(json.dumps(dict(raw_static_calls_verified=3,charged_seed_controls_passed=report['charged_unrelaxed_seed_numerical_controls_passed'],endpoint_admitted=False,output=out.relative_to(ROOT).as_posix())))
    else:print(json.dumps(dict(failure_evidence_collected=True,scientific_case_admitted=False,output=out.relative_to(ROOT).as_posix())))

if __name__=='__main__':main()
