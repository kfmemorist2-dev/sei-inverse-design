import hashlib,json,subprocess,zipfile
from pathlib import Path,PurePosixPath
ROOT=Path(__file__).resolve().parents[1];CASE='carbonate_failed_points_restart_GPU_v4'
def main():
    rows=[]
    for job,index in ((196880,18),(196547,22)):
        folder=ROOT/f'results/carbonate_restart_raw_20261117/job{job}';folder.mkdir(parents=True,exist_ok=True)
        for suffix in ('json','zip'):
            p=folder/f'job{job}.{suffix}'
            if not p.exists():subprocess.run(['scp',f'battery-server:<HPC_ROOT>/sei_inverse_design/bundles/{CASE}/{p.name}',str(p)],check=True)
        receipt=json.loads((folder/f'job{job}.json').read_bytes());archive=folder/f'job{job}.zip'
        assert receipt['source_job']==job and receipt['point']==index and receipt['array_job']==196547 and receipt['worker_exit_code']==0
        assert archive.stat().st_size==receipt['bytes'] and hashlib.sha256(archive.read_bytes()).hexdigest()==receipt['sha256']
        prefix=f'campaigns/{CASE}/point_{index:02d}/job_{job}/'
        with zipfile.ZipFile(archive) as z:
            names=z.namelist();assert len(names)==len(set(names))==receipt['files']+1
            assert not any(PurePosixPath(n).is_absolute() or '..' in PurePosixPath(n).parts or PurePosixPath(n).name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'} for n in names)
            assert z.read('executed_archiver.py')==(ROOT/'scripts/archive_carbonate_failed_restart_GPU_v4.py').read_bytes()
            manifest=json.loads(z.read(f'deployment/{CASE}/manifest.json'))
            for name,digest in manifest['files'].items():assert hashlib.sha256(z.read(f'deployment/{CASE}/'+name)).hexdigest()==digest
            state=json.loads(z.read(prefix+'status.json'))
        rows.append(dict(job=job,index=index,worker_stage=state,public_archive_SHA_and_size_verified=True,raw_scientific_audit_pending=True,elastic_admission=False))
    (ROOT/'results/carbonate_restart_raw_20261117/collection_summary.json').write_text(json.dumps(rows,indent=2),encoding='utf-8');print(json.dumps(rows))
if __name__=='__main__':main()
