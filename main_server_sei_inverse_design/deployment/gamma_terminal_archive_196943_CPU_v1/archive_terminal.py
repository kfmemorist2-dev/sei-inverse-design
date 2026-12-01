"""Compute-node archive of carbonate pilot public raw evidence; never include PAW."""
from pathlib import Path
import hashlib,json,os,subprocess,sys,zipfile
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design');CASE='gamma_Li3PO4_initial_endpoint_relax_GPU_v1'
def main():
 if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm required')
 JOB=int(sys.argv[1]);CASE=sys.argv[2]
 proof=Path(__file__).with_name('source_terminal_sacct.txt').read_bytes()
 if JOB!=196943 or CASE!='gamma_Li3PO4_initial_endpoint_relax_GPU_v1' or hashlib.sha256(proof).hexdigest()!='93551b639421d3f7c4032f94a99d3e69d59721034a3010425c5aa1885f3e0158':
  raise ValueError('Wrong frozen terminal proof or source job')
 report=proof.decode('ascii')
 valid={'COMPLETED','FAILED','CANCELLED','TIMEOUT','NODE_FAIL','OUT_OF_MEMORY','PREEMPTED'}
 if not any(fields[0]==str(JOB) and fields[1].split()[0] in valid for fields in (line.split('|') for line in report.splitlines()) if len(fields)>=3):raise ValueError('Source not terminal')
 out=ROOT/'bundles'/CASE;out.mkdir(parents=True,exist_ok=True);target=out/('archive'+os.environ['SLURM_JOB_ID']+'.zip')
 work=ROOT/'campaigns'/CASE/('job_'+str(JOB));package=ROOT/'deployment'/CASE
 allowed={'POSCAR','CONTCAR','INCAR','KPOINTS','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout','vasp.stderr','GPU_backend.json','completed.json','input_text_encoding.json','resident_memory_samples.json'}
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
