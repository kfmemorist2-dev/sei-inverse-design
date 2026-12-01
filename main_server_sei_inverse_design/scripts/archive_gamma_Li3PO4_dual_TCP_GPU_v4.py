"""Compute-node archive of carbonate pilot public raw evidence; never include PAW."""
from pathlib import Path
import hashlib,json,os,subprocess,sys,zipfile
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design');CASE='gamma_Li3PO4_charged_capacity_dual_TCP_GPU_v4'
def main():
 if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm required')
 JOB=int(sys.argv[1])
 report=subprocess.check_output(['scontrol','show','job',str(JOB),'-o'],universal_newlines=True)
 if not any('JobState='+s+' ' in report for s in ['COMPLETED','FAILED','CANCELLED','TIMEOUT','NODE_FAIL','OUT_OF_MEMORY']):raise ValueError('Source not terminal')
 out=ROOT/'bundles/gamma_Li3PO4_charged_capacity_dual_TCP_GPU_v4';out.mkdir(parents=True,exist_ok=True);target=out/('archive'+os.environ['SLURM_JOB_ID']+'.zip')
 work=ROOT/'campaigns'/CASE/('job_'+str(JOB));package=ROOT/'deployment'/CASE
 allowed={'POSCAR','CONTCAR','INCAR','KPOINTS','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout','vasp.stderr','GPU_backend.json','MPI_transport.json','completed.json','input_text_encoding.json','resident_memory_samples.json','rank_gpu_binding_0.json','rank_gpu_binding_1.json'}
 files=[]
 if work.exists():
  files.extend(p for p in work.iterdir() if p.is_file() and p.suffix in ['.json','.py'])
  for folder in work.iterdir():
   if folder.is_dir():files.extend(p for p in folder.iterdir() if p.is_file() and p.name in allowed)
 files.extend(package/name for name in json.loads((package/'manifest.json').read_bytes())['files'])
 files.append(package/'manifest.json')
 if any(p.name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for p in files):raise ValueError('Private payload rejected')
 with zipfile.ZipFile(str(target),'x',zipfile.ZIP_DEFLATED) as z:
  z.writestr('source_scontrol.txt',report);z.writestr('executed_archiver.py',Path(__file__).read_bytes())
  for p in files:z.write(str(p),str(p.relative_to(ROOT)))
 digest=hashlib.sha256(target.read_bytes()).hexdigest();receipt=dict(source_job=JOB,metadata_job=int(os.environ['SLURM_JOB_ID']),archive=str(target),bytes=target.stat().st_size,sha256=digest,files=len(files),scientific_admission=False)
 (out/('receipt'+os.environ['SLURM_JOB_ID']+'.json')).write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))
if __name__=='__main__':main()
