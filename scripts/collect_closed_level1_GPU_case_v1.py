"""Collect explicit completed Level1 Slurm archive and independently audit its raw data."""
from pathlib import Path
import argparse,hashlib,json,re,subprocess,zipfile
from audit_closed_level1_GPU_case_v1 import audit_case
ROOT=Path(__file__).resolve().parents[1]
REMOTE='<HPC_ROOT>/sei_inverse_design/'

def main():
    p=argparse.ArgumentParser();p.add_argument('--case',required=True);p.add_argument('--source-job',required=True);p.add_argument('--archive-job',required=True);args=p.parse_args()
    if not re.fullmatch(r'[A-Za-z0-9_]+',args.case) or any(not re.fullmatch(r'[1-9][0-9]*',v) for v in [args.source_job,args.archive_job]):
        raise ValueError('Explicit case and actual decimal source/archive job identities required')
    matches=[]
    for package in ['crystal_cohort_level1_GPU_v1','oxalate_level1_GPU_v1']:
        for entry in json.loads((ROOT/'deployment'/package/'manifest.json').read_bytes())['materials']:
            if entry['case']==args.case:matches.append(entry)
    if len(matches)!=1:raise ValueError('Unique frozen submitted case required')
    scheduler=subprocess.check_output(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','battery-server',
        f'sacct -j {args.source_job},{args.archive_job} --format=JobIDRaw,JobName,State,ExitCode,NodeList -n -P'],text=True)
    rows={v[0]:v for line in scheduler.splitlines() if len(v:=line.split('|'))>=5}
    for job in [args.source_job,args.archive_job]:
        if rows.get(job,[])[2:4]!=['COMPLETED','0:0']:raise ValueError('Original source and archive must both complete; do not replace live jobs')
    if not rows[args.source_job][4].startswith('gpu'):raise ValueError('Level1 source did not run on a GPU node')
    dest=ROOT/'results/crystal_Level1_raw_audits'/args.case/('job_'+args.source_job)
    dest.mkdir(parents=True,exist_ok=False)
    receipt_path=dest/'collection_receipt.json'
    subprocess.run(['scp','battery-server:'+REMOTE+'bundles/closed_level1_cases/archive_'+args.archive_job+'.json',str(receipt_path)],check=True)
    receipt=json.loads(receipt_path.read_bytes())
    if receipt['case']!=args.case or receipt['source_job']!=int(args.source_job) or receipt['archive_Slurm_job']!=args.archive_job or receipt['licensed_payload_included']:
        raise ValueError('Actual archive source identity differs')
    if not receipt['archive'].startswith(REMOTE+'bundles/closed_level1_cases/') or '..' in Path(receipt['archive']).parts:
        raise ValueError('Archive path leaves selected public directory')
    target=dest/Path(receipt['archive']).name
    subprocess.run(['scp','battery-server:'+receipt['archive'],str(target)],check=True)
    if target.stat().st_size!=receipt['bytes'] or hashlib.sha256(target.read_bytes()).hexdigest()!=receipt['sha256']:raise ValueError('Transfer length or SHA differs')
    with zipfile.ZipFile(target) as z:
        if len(z.namelist())!=receipt['files'] or any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for n in z.namelist()):
            raise ValueError('Unexpected public archive members')
    receipt.update(local_file=target.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True)
    receipt_path.write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    (dest/'scheduler_accounting.txt').write_text(scheduler,encoding='utf-8')
    report=audit_case(ROOT,receipt_path)
    (dest/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    (dest/'analysis.executed_analyzer.py').write_bytes((ROOT/'scripts/audit_closed_level1_GPU_case_v1.py').read_bytes())
    print(json.dumps(dict(case=args.case,source_job=int(args.source_job),raw_stages_verified=len(report['raw_checks']),
        parent_and_controls_verified=report['raw_level1_parent_and_controls_audit_passed'],
        sampled_PBE_gap_eV=report['sampled_electronic_edges']['final_static']['integer_filling_indirect_gap_eV'],
        output=dest.relative_to(ROOT).as_posix(),database_admission_performed=False)))

if __name__=='__main__':main()
