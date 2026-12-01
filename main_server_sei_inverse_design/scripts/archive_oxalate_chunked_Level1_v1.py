"""Archive the terminal GPU recovery, including incomplete/failed raw chunks."""
from pathlib import Path
from datetime import datetime, timezone
import argparse, hashlib, json, os, re, subprocess, zipfile

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
CASE='oxalate_Level1_chunked_GPU_v1'
TERMINAL={'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}
PUBLIC={'POSCAR','INCAR','KPOINTS','CONTCAR','vasprun.xml','OUTCAR','OSZICAR','vasp.stdout',
        'completed.json','GPU_backend.json','mpi_allocation.json','resident_memory_samples.json'}
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('--source-job',type=int,required=True);p.add_argument('--manifest-sha256',required=True);args=p.parse_args()
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('SLURM_JOB_NODELIST') or args.source_job<=0:
        raise RuntimeError('Actual Slurm metadata allocation and numeric source required')
    package=ROOT/'deployment'/CASE;manifest=(package/'manifest.json').read_bytes();config=json.loads(manifest)
    if sha(manifest)!=args.manifest_sha256:raise ValueError('Frozen recovery package differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen recovery helper/input differs')
    scheduler=subprocess.check_output(['scontrol','show','job',str(args.source_job),'-o'],text=True)
    fields=dict(re.findall(r'(?:^|\s)([A-Za-z]+)=([^\s]+)',scheduler))
    if fields.get('JobId')!=str(args.source_job) or fields.get('JobName')!='sei_oxalate_L1_chunked_GPU' or fields.get('JobState') not in TERMINAL:
        raise ValueError('Specific recovery source is not terminal; never archive a live leaf')
    work=ROOT/'campaigns'/CASE/config['source_case']['case']/('job_'+str(args.source_job))
    selected=[];state=None;points=[]
    if work.exists():
        selected.extend(p for p in work.iterdir() if p.is_file() and p.suffix in {'.json','.py'})
        if (work/'status.json').exists():
            state=json.loads((work/'status.json').read_bytes())
            if state['Slurm_job']!=str(args.source_job) or state['source']!=config['source_case'] or state['package_manifest_sha256']!=sha(manifest):
                raise ValueError('Actual recovery case/source differs')
        if (work/'partial_result.json').exists():points=json.loads((work/'partial_result.json').read_bytes())['points']
        for leaf in work.iterdir():
            if leaf.is_dir() and re.fullmatch(r'relax_chunk_[0-9]{2}|final_static|final_cutoff_control|final_kpoint_control',leaf.name):
                selected.extend(p for p in leaf.iterdir() if p.is_file() and p.name in PUBLIC)
        for row in points:
            leaf=work/row['label']
            if not (leaf/'completed.json').exists() or sha((leaf/'vasprun.xml').read_bytes())!=row['XML_sha256'] or sha((leaf/'CONTCAR').read_bytes())!=row['CONTCAR_sha256']:
                raise ValueError('Declared closed recovery stage hashes differ')
    selected.extend(package/name for name in config['files']);selected.append(package/'manifest.json')
    dest=ROOT/'bundles/oxalate_chunked_Level1';dest.mkdir(parents=True,exist_ok=True);archive_job=os.environ['SLURM_JOB_ID']
    archive=dest/f'{CASE}_source{args.source_job}_archive{archive_job}.zip'
    with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
        for path in sorted(set(selected)):z.write(path,path.relative_to(ROOT))
        z.writestr('source_scheduler_scontrol.txt',scheduler);z.writestr('executed_archiver.py',Path(__file__).read_bytes())
    r=dict(case=CASE,material_case=config['source_case']['case'],source_job=args.source_job,source_scheduler_state=fields['JobState'],
           source_work=work.relative_to(ROOT).as_posix(),source_stage=state['stage'] if state else 'no_source_status_written',
           archive_Slurm_job=archive_job,archive=str(archive),bytes=archive.stat().st_size,sha256=sha(archive.read_bytes()),
           files=len(set(selected))+2,closed_stages=len(points),terminal_failed_or_partial_raw_retained=True,
           package_manifest_sha256=sha(manifest),licensed_payload_included=False,scientific_case_admitted=False,
           utc=datetime.now(timezone.utc).isoformat())
    (dest/f'archive_{archive_job}.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))

if __name__=='__main__':main()
