"""Retain failed GPU Level1 evidence and preceding closed scans, without DFT admission."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,os,re,subprocess,zipfile
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm metadata allocation required')
    p=argparse.ArgumentParser();p.add_argument('--source-job',required=True);p.add_argument('--scheduler-proof',type=Path,required=True);p.add_argument('--scheduler-proof-sha256',required=True);args=p.parse_args()
    if not re.fullmatch('[1-9][0-9]*',args.source_job):raise ValueError('Actual numeric source required')
    # Terminal source was purged from scontrol; use a fresh login-node sacct
    # observation captured before submission, bound byte-for-byte to this job.
    if ROOT.resolve() not in args.scheduler_proof.resolve().parents or sha(args.scheduler_proof)!=args.scheduler_proof_sha256:raise ValueError('Frozen scheduler proof changed or leaves project')
    proof=json.loads(args.scheduler_proof.read_bytes());record=proof['source_record']
    if record['JobIDRaw']!=args.source_job or record['State'] not in {'FAILED','OUT_OF_MEMORY','NODE_FAIL','CANCELLED','TIMEOUT'} or record['JobName']!='sei_oxalate_L1_GPU_v1' or proof['authority']!='live_login_sacct_observation':raise ValueError('Selected source is not confirmed terminal failure')
    package=ROOT/'deployment/oxalate_level1_GPU_v1';config=json.loads((package/'manifest.json').read_bytes());entry=config['materials'][0]
    if entry['case']!='Li2C2O4_MP1190287':raise ValueError('Unexpected frozen oxalate case')
    work=ROOT/'campaigns/crystal_level1_GPU_v1'/entry['case']/('job_'+args.source_job)
    actual=json.loads((work/'status.json').read_bytes())
    if actual['Slurm_job']!=args.source_job or actual['source']!=entry or actual['stage']!='failed_requires_review' or actual['package_manifest_sha256']!=sha(package/'manifest.json') or json.loads((work/'frozen_manifest.json').read_bytes())!=config:raise ValueError('Actual failed case execution identity differs')
    partial=json.loads((work/'partial_result.json').read_bytes());rows=partial['points']
    for row in rows:
        leaf=work/row['label']
        if sha(leaf/'vasprun.xml')!=row['XML_sha256'] or sha(leaf/'CONTCAR')!=row['CONTCAR_sha256']:raise ValueError('Earlier closed scan changed')
    selected=[]
    def add(path):
        if path.name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} or not path.is_file():return
        if ROOT.resolve() not in path.resolve().parents:raise ValueError('Public archive member leaves project')
        selected.append(path)
    for path in package.rglob('*'):add(path)
    for path in work.iterdir():
        if path.is_file() and path.suffix in ['.json','.py','.txt']:add(path)
        elif path.is_dir():
            for child in path.iterdir():add(child)
    add(ROOT/'logs'/('oxalate_L1_'+args.source_job+'_0.log'));add(Path(__file__));add(ROOT/'scripts/archive_failed_oxalate_level1_v1.sbatch')
    dest=ROOT/'bundles/failed_level1_cases';dest.mkdir(parents=True,exist_ok=True)
    target=dest/(entry['case']+'_source'+args.source_job+'_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'.zip')
    with zipfile.ZipFile(target,'x',zipfile.ZIP_DEFLATED) as z:
        for path in sorted(set(selected)):z.write(path,path.relative_to(ROOT))
        z.writestr('source_scheduler_sacct_proof.json',args.scheduler_proof.read_bytes())
    receipt=dict(case=entry['case'],source_job=int(args.source_job),source_failed=True,source_scheduler_proof_sha256=args.scheduler_proof_sha256,source_scheduler_proof_observed_utc=proof['observed_utc'],archive_job=int(os.environ['SLURM_JOB_ID']),archive=str(target),bytes=target.stat().st_size,sha256=sha(target),files=len(set(selected))+1,earlier_closed_scans=len(rows),licensed_payload_included=False,relaxation_parent_admitted=False,scientific_case_admitted=False)
    (dest/('archive_'+os.environ['SLURM_JOB_ID']+'.json')).write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))

if __name__=='__main__':main()
