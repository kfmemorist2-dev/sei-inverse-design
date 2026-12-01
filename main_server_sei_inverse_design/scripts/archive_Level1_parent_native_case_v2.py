"""Slurm-only terminal native-case archive including certificate evidence."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,os,re,subprocess,zipfile
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
EXCLUDED={'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'}
TERMINAL={'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Actual Slurm postprocessing allocation required')
    parser=argparse.ArgumentParser();parser.add_argument('--source-job',required=True);args=parser.parse_args()
    if not re.fullmatch(r'[1-9][0-9]*',args.source_job):raise ValueError('Actual decimal source job required')
    package=ROOT/'deployment/LiOH_Level2_native_GPU_v1';config=json.loads((package/'manifest.json').read_text());meta=config['metadata']
    accounting=subprocess.check_output(['scontrol','show','job',args.source_job,'-o'],text=True)
    found=re.search(r'(?:^|\s)JobState=([^\s]+)',accounting)
    if found is None or found.group(1) not in TERMINAL:raise ValueError('Source allocation is not confirmed terminal; never archive writing raw stages')
    if 'JobName=sei_LiOH_native_L2_GPU ' not in accounting or f'JobId={args.source_job} ' not in accounting:raise ValueError('Source job is not the explicitly selected native case')
    work=ROOT/'campaigns/Level1_parent_native_elastic_GPU_v1'/meta['case']/('job_'+args.source_job)
    selected=[];rows=[];has_certificate=False
    def add(path):
        path=Path(path)
        if path.name in EXCLUDED:return
        if not path.is_file():return
        resolved=path.resolve()
        if ROOT.resolve() not in resolved.parents:raise ValueError('Archive member leaves the project')
        selected.append(path)
    def public_leaf(path):
        if path.is_dir():
            for child in path.iterdir():
                if child.is_file():add(child)
    for path in package.rglob('*'):
        if path.is_file():add(path)
    add(Path(__file__))
    add(ROOT/'scripts/archive_Level1_parent_native_case_v2.sbatch')
    add(ROOT/'logs'/('LiOH_native_L2_'+args.source_job+'.log'))
    if work.exists():
        for path in work.iterdir():
            if path.is_file() and path.suffix in ['.json','.py','.txt']:add(path)
        frozen=work/'frozen_manifest.json';status=work/'status.json'
        if frozen.exists() and json.loads(frozen.read_text())!=config:raise ValueError('Actual frozen native manifest differs')
        state=json.loads(status.read_text()) if status.exists() else {}
        if state and (state['Slurm_job']!=args.source_job or state['package_manifest_sha256']!=sha(package/'manifest.json')):raise ValueError('Actual native source identity differs')
        if found.group(1)=='COMPLETED' and (not frozen.exists() or not state):raise ValueError('Completed source has no complete execution identity')
        result=work/'result.json';partial=work/'partial_result.json'
        if result.exists():rows=json.loads(result.read_text())['results']
        elif partial.exists():rows=json.loads(partial.read_text())['results']
        for row in rows:
            spec=next(r for r in config['records'] if r['label']==row['spec']['label'])
            if row['spec']!=spec:raise ValueError('Actual closed native spec differs')
            leaf=work/spec['label']
            if sha(leaf/'vasprun.xml')!=row['XML_sha256'] or sha(leaf/'OUTCAR')!=row['OUTCAR_sha256'] or sha(leaf/'POSCAR')!=row['POSCAR_sha256']:raise ValueError('Closed native raw/report binding differs')
        # Source allocation is terminal: retain both closed and failed raw stages.
        for spec in config['records']:public_leaf(work/spec['label'])
        snapshot=work/'native_certificate_snapshot.json'
        if snapshot.exists():
            cert=json.loads(snapshot.read_text());has_certificate=True
            if cert['hostname']!=state['hostname'] or cert['binary_sha256']!=config['required_GPU_binary_sha256']:raise ValueError('Captured certificate is for another host/backend')
            report=Path(cert['calibration_report_file'])
            if ROOT.resolve() not in report.resolve().parents or sha(report)!=cert['calibration_report_sha256']:raise ValueError('Captured calibration report changed or leaves project')
            add(snapshot);add(report);add(report.parent/'GPU_use.json')
            calibration=json.loads(report.read_text())
            for row in calibration['results']:
                leaf=Path(row['native_quantum_output_dir'])
                if sha(leaf/'vasprun.xml')!=row['XML_sha256'] or sha(leaf/'OUTCAR')!=row['native_OUTCAR_sha256']:raise ValueError('Original calibration quantum evidence differs')
                public_leaf(leaf)
            calibration_package=ROOT/'deployment/native_GPU_elastic_qualification_v1'
            for p in calibration_package.rglob('*'):
                if p.is_file():add(p)
    # A failed first-time qualification may terminate before its certificate.
    calibration_attempt=ROOT/'campaigns/native_GPU_elastic_main_v1'/('job_'+args.source_job)
    if calibration_attempt.exists():
        for path in calibration_attempt.iterdir():
            if path.is_file() and path.suffix in ['.json','.py','.txt']:add(path)
        public_leaf(calibration_attempt/'Li2S')
    if not selected:raise ValueError('No terminal source evidence available')
    dest=ROOT/'bundles/native_Level2_cases';dest.mkdir(parents=True,exist_ok=True);stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    archive=dest/(meta['case']+'_source'+args.source_job+'_'+stamp+'.zip')
    with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
        for path in sorted(set(selected)):z.write(path,path.relative_to(ROOT))
        z.writestr('source_scheduler_scontrol.txt',accounting)
    receipt=dict(case=meta['case'],source_job=int(args.source_job),source_scheduler_state=found.group(1),archive=str(archive),bytes=archive.stat().st_size,sha256=sha(archive),files=len(set(selected))+1,closed_native_records=len(rows),expected_native_records=len(config['records']),captured_certificate_and_calibration_evidence=has_certificate,scientific_case_accepted=False,licensed_payload_included=False,archive_Slurm_job=os.environ['SLURM_JOB_ID'])
    (dest/('archive_'+os.environ['SLURM_JOB_ID']+'.json')).write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))


if __name__=='__main__':main()
