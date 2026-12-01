"""Slurm metadata archive of one terminal normal-strain refinement attempt."""
from pathlib import Path
from datetime import datetime, timezone
import argparse, hashlib, json, os, re, subprocess, zipfile

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
CASE='LiOH_soft_strain_GPU_v1'
TERMINAL={'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}
PUBLIC={'POSCAR','INCAR','KPOINTS','CONTCAR','vasprun.xml','OUTCAR','OSZICAR','vasp.stdout',
        'completed.json','GPU_backend.json','mpi_allocation.json','input_text_encoding.json'}

def sha(data): return hashlib.sha256(data).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('--array-job',type=int,required=True);p.add_argument('--index',type=int,required=True)
    p.add_argument('--manifest-sha256',required=True);p.add_argument('--source-accounting',type=Path);p.add_argument('--accounting-sha256');args=p.parse_args()
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('SLURM_JOB_NODELIST'):
        raise RuntimeError('Allocated Slurm metadata node required')
    package=ROOT/'deployment'/CASE;manifest=(package/'manifest.json').read_bytes();config=json.loads(manifest)
    if sha(manifest)!=args.manifest_sha256 or args.index not in [p['index'] for p in config['points']] or args.array_job<=0:
        raise ValueError('Frozen refinement/explicit source alias differs')
    alias=f'{args.array_job}_{args.index}'
    proof_member='source_scheduler_scontrol.txt'
    if args.source_accounting:
        data=args.source_accounting.read_bytes()
        if sha(data)!=args.accounting_sha256:raise ValueError('Actual accounting proof changed')
        scheduler=data.decode();rows=[x.split('|') for x in scheduler.splitlines()]
        selected_rows=[x for x in rows if len(x)>=5 and x[1]==alias and x[0].isdecimal() and x[2] in TERMINAL]
        if len(selected_rows)!=1:raise ValueError('Unique actual terminal array proof required')
        actual,state=selected_rows[0][0],selected_rows[0][2]
        proof_member='source_scheduler_accounting.txt'
    else:
        scheduler=subprocess.check_output(['scontrol','show','job',alias,'-o'],universal_newlines=True)
        fields=dict(re.findall(r'(?:^|\s)([A-Za-z]+)=([^\s]+)',scheduler))
        if fields.get('ArrayJobId')!=str(args.array_job) or fields.get('ArrayTaskId')!=str(args.index):raise ValueError('Actual scheduler array identity differs')
        actual=fields.get('JobId','');state=fields.get('JobState')
        if not actual.isdecimal() or int(actual)<=0 or state not in TERMINAL:raise ValueError('Actual terminal numeric source required')
    work=ROOT/'campaigns'/CASE/f'point_{args.index:02d}'/('job_'+actual)
    selected=[]
    if work.exists():
        selected.extend(p for p in work.iterdir() if p.is_file() and p.suffix in {'.json','.py'})
        leaf=work/'relax'
        if leaf.exists(): selected.extend(p for p in leaf.iterdir() if p.is_file() and p.name in PUBLIC)
    dest=ROOT/'bundles/LiOH_soft_point_checks';dest.mkdir(parents=True,exist_ok=True)
    archive_job=os.environ['SLURM_JOB_ID'];archive=dest/f'{CASE}_point{args.index:02d}_source{actual}_archive{archive_job}.zip'
    with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
        for path in sorted(set(selected)):z.write(path,path.relative_to(ROOT))
        z.writestr(proof_member,scheduler)
        z.writestr('executed_archiver.py',Path(__file__).read_bytes())
        z.writestr('frozen_manifest.json',manifest)
    report=dict(case=CASE,index=args.index,source_array_job=args.array_job,source_alias=alias,source_job=int(actual),
                source_scheduler_state=state,source_work=work.relative_to(ROOT).as_posix(),
                archive_Slurm_job=archive_job,archive=str(archive),bytes=archive.stat().st_size,
                sha256=sha(archive.read_bytes()),files=len(set(selected))+3,licensed_payload_included=False,
                package_manifest_sha256=sha(manifest),scientific_case_admitted=False,
                scheduler_proof_member=proof_member,utc=datetime.now(timezone.utc).isoformat())
    (dest/f'archive_{archive_job}.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report))

if __name__=='__main__':main()
