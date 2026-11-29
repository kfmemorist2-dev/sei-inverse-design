"""Collect an already completed Slurm native archive, preserving failure evidence."""
from pathlib import Path
import argparse, json, re, subprocess, zipfile
from audit_Level1_parent_native_case_v2 import ROOT, REMOTE_ROOT, sha, audit

def main():
    p=argparse.ArgumentParser();p.add_argument('--archive-job',required=True);args=p.parse_args()
    if not re.fullmatch(r'[1-9][0-9]*',args.archive_job): raise ValueError('Actual decimal archive job required')
    source=json.loads((ROOT/'results/LiOH_Level2_terminal_archive_submission.json').read_bytes())
    if int(args.archive_job)!=source['metadata_archive_job']: raise ValueError('Archive is not the explicitly registered job')
    source_job=source['source_GPU_job']
    accounting=subprocess.check_output(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','battery-server',
        f'sacct -j {source_job},{args.archive_job} --format=JobIDRaw,State,ExitCode,NodeList -n -P'],text=True)
    rows={r[0]:r for line in accounting.splitlines() if len(r:=line.split('|'))>=4}
    if rows.get(args.archive_job,[])[1:3]!=['COMPLETED','0:0']: raise ValueError('Archive job is not completed; retain the existing live handle')
    if str(source_job) not in rows: raise ValueError('Original source accounting absent')
    source_state=rows[str(source_job)][1].split()[0]
    if source_state not in {'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}:
        raise ValueError('Original source is not terminal')
    out=ROOT/'results/Level1_parent_native_raw_audits'/('LiOH_COD9008958_job'+str(source_job))
    out.mkdir(parents=True,exist_ok=False)
    receipt_path=out/'collection_receipt.json'
    subprocess.run(['scp','battery-server:'+REMOTE_ROOT+'bundles/native_Level2_cases/archive_'+args.archive_job+'.json',str(receipt_path)],check=True)
    receipt=json.loads(receipt_path.read_bytes())
    if receipt['source_job']!=source_job or receipt['archive_Slurm_job']!=args.archive_job or receipt['source_scheduler_state']!=source_state or receipt['licensed_payload_included']:
        raise ValueError('Actual archive/source identity differs')
    if not receipt['archive'].startswith(REMOTE_ROOT+'bundles/native_Level2_cases/') or '..' in Path(receipt['archive']).parts:
        raise ValueError('Archive leaves selected project path')
    target=out/Path(receipt['archive']).name
    subprocess.run(['scp','battery-server:'+receipt['archive'],str(target)],check=True)
    if target.stat().st_size!=receipt['bytes'] or sha(target.read_bytes())!=receipt['sha256']: raise ValueError('Transfer length or SHA differs')
    with zipfile.ZipFile(target) as z:
        if len(z.namelist())!=receipt['files'] or any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for n in z.namelist()):
            raise ValueError('Unexpected public archive members')
    receipt.update(local_file=target.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True)
    receipt_path.write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    (out/'scheduler_accounting.txt').write_text(accounting,encoding='utf-8')
    if source_state=='COMPLETED':
        report=audit(receipt_path)
        (out/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
        (out/'analysis.executed_analyzer.py').write_bytes((ROOT/'scripts/audit_Level1_parent_native_case_v2.py').read_bytes())
        print(json.dumps(dict(source_job=source_job,raw_native_outputs_verified=True,numerical_elastic_QA_passed=report['numerical_elastic_QA_passed'],output=out.relative_to(ROOT).as_posix())))
    else:
        print(json.dumps(dict(source_job=source_job,source_state=source_state,failure_evidence_collected=True,scientific_case_admitted=False,output=out.relative_to(ROOT).as_posix())))

if __name__=='__main__':main()
