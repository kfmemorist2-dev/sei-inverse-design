"""Archive terminal charged-seed raw evidence on a Slurm metadata node."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,os,re,subprocess,zipfile
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm postprocessing allocation required')
    p=argparse.ArgumentParser();p.add_argument('--source-job',required=True);args=p.parse_args()
    if not re.fullmatch('[1-9][0-9]*',args.source_job):raise ValueError('Actual decimal source job required')
    accounting=subprocess.check_output(['scontrol','show','job',args.source_job,'-o'],text=True)
    state=re.search(r'(?:^|\s)JobState=([^\s]+)',accounting)
    if state is None or state[1] not in {'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}:raise ValueError('Original allocation is not confirmed terminal')
    if f'JobId={args.source_job} ' not in accounting or 'JobName=sei_LiCl_charged_seed_GPU ' not in accounting:raise ValueError('Wrong explicitly selected source')
    package=ROOT/'deployment/LiCl_charged_seed_static_GPU_v1';config=json.loads((package/'manifest.json').read_bytes());case=config['metadata']['case']
    work=ROOT/'campaigns/Level1_parent_charged_seed_GPU_v1'/case/('job_'+args.source_job);selected=[];rows=[]
    def add(path):
        if path.name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} or not path.is_file():return
        if ROOT.resolve() not in path.resolve().parents:raise ValueError('Public archive member leaves project')
        selected.append(path)
    for path in package.rglob('*'):add(path)
    for path in [Path(__file__),ROOT/'scripts/archive_LiCl_charged_seed_static_v1.sbatch',ROOT/'logs'/('LiCl_charged_seed_'+args.source_job+'.log')]:add(path)
    if work.exists():
        for path in work.iterdir():
            if path.is_file() and path.suffix in ['.json','.py','.txt']:add(path)
        status=work/'status.json';actual=json.loads(status.read_bytes()) if status.exists() else {}
        if actual and (actual['Slurm_job']!=args.source_job or actual['source']!=config['metadata'] or actual['package_manifest_sha256']!=sha(package/'manifest.json')):raise ValueError('Actual charged source identity differs')
        if state[1]=='COMPLETED' and not actual:raise ValueError('Completed job lacks execution identity')
        for name in ['result.json','partial_result.json']:
            if (work/name).exists():rows=json.loads((work/name).read_bytes())['results'];break
        for row in rows:
            spec=next(s for s in config['records'] if s['label']==row['spec']['label']);leaf=work/spec['folder']
            if spec!=row['spec'] or any(sha(leaf/name)!=row[field] for name,field in [('vasprun.xml','XML_sha256'),('OUTCAR','OUTCAR_sha256'),('POSCAR','POSCAR_sha256')]):raise ValueError('Closed charged raw/report binding differs')
        for spec in config['records']:
            leaf=work/spec['folder']
            if leaf.is_dir():
                for path in leaf.iterdir():add(path)
    dest=ROOT/'bundles/charged_seed_static_cases';dest.mkdir(parents=True,exist_ok=True);stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    archive=dest/(case+'_source'+args.source_job+'_'+stamp+'.zip')
    with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
        for path in sorted(set(selected)):z.write(path,path.relative_to(ROOT))
        z.writestr('source_scheduler_scontrol.txt',accounting)
    receipt=dict(case=case,source_job=int(args.source_job),source_scheduler_state=state[1],archive_Slurm_job=os.environ['SLURM_JOB_ID'],archive=str(archive),bytes=archive.stat().st_size,sha256=sha(archive),files=len(set(selected))+1,closed_static_calls=len(rows),expected_static_calls=3,licensed_payload_included=False,scientific_case_admitted=False,endpoint_relaxed=False,barrier_or_conductivity_admitted=False)
    (dest/('archive_'+os.environ['SLURM_JOB_ID']+'.json')).write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))

if __name__=='__main__':main()
