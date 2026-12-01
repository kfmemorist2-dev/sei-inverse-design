"""Compute-node archive of carbonate pilot public raw evidence; never include PAW."""
from pathlib import Path
import hashlib,json,os,sys,zipfile
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design');CASE='carbonate_failed_points_restart_GPU_v4'
def main():
 if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm required')
 JOB=int(os.environ['SLURM_JOB_ID']);point=int(os.environ['SLURM_ARRAY_TASK_ID'])
 if point not in [*range(8),*range(9,24)]:raise ValueError('Unregistered array index')
 out=ROOT/'bundles/carbonate_failed_points_restart_GPU_v4';out.mkdir(parents=True,exist_ok=True)
 target=out/('job'+str(JOB)+'.zip')
 work=ROOT/'campaigns'/CASE/('point_%02d' % point)/('job_'+str(JOB));package=ROOT/'deployment'/CASE
 allowed={'POSCAR','CONTCAR','INCAR','KPOINTS','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout','vasp.stderr','GPU_backend.json','completed.json','input_text_encoding.json','resident_memory_samples.json'}
 files=[]
 if work.exists():
  files.extend(p for p in work.iterdir() if p.is_file() and p.suffix in ['.json','.py'])
  for folder in work.iterdir():
   if folder.is_dir():files.extend(p for p in folder.iterdir() if p.is_file() and p.name in allowed)
 files.extend(p for p in package.iterdir() if p.is_file())
 if any(p.name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for p in files):raise ValueError('Private payload rejected')
 pending=target.with_suffix('.zip.partial')
 with zipfile.ZipFile(str(pending),'x',zipfile.ZIP_DEFLATED) as z:
  z.writestr('executed_archiver.py',Path(__file__).read_bytes())
  for p in files:z.write(str(p),str(p.relative_to(ROOT)))
 pending.replace(target)
 digest=hashlib.sha256(target.read_bytes()).hexdigest();receipt=dict(source_job=JOB,array_job=int(os.environ['SLURM_ARRAY_JOB_ID']),point=point,worker_exit_code=int(sys.argv[1]),archive=str(target),bytes=target.stat().st_size,sha256=digest,files=len(files),scientific_admission=False)
 target.with_suffix('.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))
if __name__=='__main__':main()
