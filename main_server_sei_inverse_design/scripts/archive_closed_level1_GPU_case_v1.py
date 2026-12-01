"""Slurm-only archive of an explicitly closed Level1 case; no PAW/cache export."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,os,re,zipfile
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm postprocessing allocation required')
    p=argparse.ArgumentParser();p.add_argument('--case',required=True);p.add_argument('--source-job',required=True);p.add_argument('--closed-stages-only',action='store_true');args=p.parse_args()
    if not re.fullmatch(r'[A-Za-z0-9_]+',args.case) or not re.fullmatch(r'[1-9][0-9]*',args.source_job):raise ValueError('Explicit safe case and actual decimal source job required')
    matches=[]
    for name in ['crystal_cohort_level1_GPU_v1','oxalate_level1_GPU_v1']:
        package=ROOT/'deployment'/name;manifest=json.loads((package/'manifest.json').read_text())
        for entry in manifest['materials']:
            if entry['case']==args.case:matches.append((package,manifest,entry))
    if len(matches)!=1:raise ValueError('Unique frozen submitted material required')
    package,manifest,entry=matches[0];work=ROOT/'campaigns/crystal_level1_GPU_v1'/args.case/('job_'+args.source_job)
    state_bytes=(work/'status.json').read_bytes();state=json.loads(state_bytes);snapshots={work/'status.json':state_bytes}
    if args.closed_stages_only:
        partial_bytes=(work/'partial_result.json').read_bytes();snapshots[work/'partial_result.json']=partial_bytes
        result=dict(source=state['source'],points=json.loads(partial_bytes)['points'])
        if not result['points']:raise ValueError('No closed stage to checkpoint')
    else:result=json.loads((work/'result.json').read_text())
    if state['Slurm_job']!=args.source_job or (not args.closed_stages_only and state['stage'] not in ['closed_parent_requires_independent_raw_audit','closed_parent_requires_numerical_review']):
        raise ValueError('Case has not closed normally')
    if state['source']!=entry or result['source']!=entry or state['package_manifest_sha256']!=sha(package/'manifest.json') or json.loads((work/'frozen_manifest.json').read_text())!=manifest:
        raise ValueError('Actual source case differs from frozen package')
    selected=[p for p in work.iterdir() if p.is_file() and p.suffix in ['.json','.py'] and not (args.closed_stages_only and p.name=='result.json')]
    guard=work/'memory_guard_v1'
    if guard.exists():selected.extend(p for p in guard.iterdir() if p.is_file() and (p.suffix in ['.json','.py'] or (p.suffix=='.jsonl' and not args.closed_stages_only)))
    for row in result['points']:
        label=row['label']
        if not re.fullmatch(r'[A-Za-z0-9_.]+',label):raise ValueError('Unsafe scientific stage label')
        leaf=work/label
        if not (leaf/'completed.json').exists() or sha(leaf/'vasprun.xml')!=row['XML_sha256'] or sha(leaf/'CONTCAR')!=row['CONTCAR_sha256']:raise ValueError('Scientific point has not closed consistently')
        selected.extend(p for p in leaf.iterdir() if p.is_file() and p.name not in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'})
    dest=ROOT/'bundles'/('partial_level1_cases' if args.closed_stages_only else 'closed_level1_cases');dest.mkdir(parents=True,exist_ok=True);stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    target=dest/(args.case+'_source'+args.source_job+'_'+stamp+'.zip')
    with zipfile.ZipFile(target,'x',zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(set(selected)):
            if path in snapshots:archive.writestr(path.relative_to(ROOT).as_posix(),snapshots[path])
            else:archive.write(path,path.relative_to(ROOT))
    receipt=dict(case=args.case,source_job=int(args.source_job),archive=str(target),bytes=target.stat().st_size,sha256=sha(target),files=len(set(selected)),stages=len(result['points']),scientific_case_accepted=False,licensed_payload_included=False,archive_Slurm_job=os.environ['SLURM_JOB_ID'],closed_stages_only_snapshot=args.closed_stages_only,case_closed=not args.closed_stages_only)
    (dest/('archive_'+os.environ['SLURM_JOB_ID']+'.json')).write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))


if __name__=='__main__':main()
