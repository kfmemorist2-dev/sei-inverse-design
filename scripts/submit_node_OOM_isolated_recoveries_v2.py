"""Submit explicit isolated/serialized GPU recoveries and terminal-only archives."""
from pathlib import Path
from datetime import datetime,timezone
import json,hashlib,subprocess,tempfile,re
ROOT=Path(__file__).resolve().parents[1];REMOTE='<HPC_ROOT>/sei_inverse_design/'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ssh(s):return subprocess.check_output(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','battery-server',s],text=True)
def main():
 plan=json.loads((ROOT/'results/node_OOM_isolated_recovery_preparation_v2.json').read_bytes());receipt=ROOT/'results/node_OOM_isolated_recovery_submissions_v2.json';saved=json.loads(receipt.read_bytes()) if receipt.exists() else dict(jobs=[],new_CPU_scientific_jobs=0,exclusive_single_GPU_node=True,excluded_nodes=['gpu03','gpu04'],no_existing_job_cancelled=True)
 actual=ssh('sacct -j 195575,195577 -X -n -P -o JobIDRaw,State,ExitCode')
 if not all(any(line.split('|')[:3]==[str(job),'FAILED','1:0'] for line in actual.splitlines()) for job in [195575,195577]):raise ValueError('Both specific terminal failures must be verified')
 for name in ['archive_isolated_recovery_v2.py','archive_isolated_recovery_v2.sbatch']:subprocess.run(['scp',str(ROOT/'scripts'/name),'battery-server:'+REMOTE+'scripts/'+name],check=True)
 def save():
  temporary=receipt.with_suffix('.tmp');temporary.write_text(json.dumps(saved,indent=2),encoding='utf-8');temporary.replace(receipt)
 for row in plan['packages']:
  existing=next((r for r in saved['jobs'] if r['material']==row['material']),None)
  package=ROOT/row['package'];batch=Path(row['batch']);manifest=package/'manifest.json';cfg=json.loads(manifest.read_bytes())
  if sha(manifest)!=row['manifest_sha256']:raise ValueError('Prepared package changed')
  for name,digest in cfg['files'].items():
   if sha(package/name)!=digest:raise ValueError('Frozen isolated input changed')
  if existing:
   if existing['package_manifest_sha256']!=sha(manifest):raise ValueError('Do not overwrite submitted scientific lineage')
  else:
   ssh('test ! -e '+REMOTE+'deployment/'+package.name)
   subprocess.run(['scp','-r',str(package),'battery-server:'+REMOTE+'deployment/'],check=True);subprocess.run(['scp',str(batch),'battery-server:'+REMOTE+'scripts/'+batch.name],check=True)
   with tempfile.TemporaryDirectory() as tmp:
    for remote,local in [('deployment/'+package.name+'/manifest.json',manifest),('scripts/'+batch.name,batch)]:
     target=Path(tmp)/local.name;subprocess.run(['scp','battery-server:'+REMOTE+remote,str(target)],check=True)
     if sha(target)!=sha(local):raise ValueError('Remote small manifest/wrapper readback differs')
   dependency=saved['jobs'][0]['Slurm_job'] if saved['jobs'] else row['previous_failed_job'];response=ssh(f'sbatch --parsable --dependency=afterany:{dependency} {REMOTE}scripts/{batch.name}').strip()
   if not re.fullmatch(r'[1-9][0-9]*(?:;[A-Za-z0-9_.-]+)?',response):raise ValueError('Unexpected sbatch response; inspect before retry')
   existing=dict(material=row['material'],Slurm_job=int(response.split(';')[0]),package=row['package'],package_manifest_sha256=sha(manifest),previous_failed_job=row['previous_failed_job'],dependency='afterany:'+str(dependency),archive_job=None,utc=datetime.now(timezone.utc).isoformat());saved['jobs'].append(existing);save();print(json.dumps(existing),flush=True)
  if existing['archive_job'] is None:
   response=ssh(f'sbatch --parsable --dependency=afterany:{existing["Slurm_job"]} {REMOTE}scripts/archive_isolated_recovery_v2.sbatch {row["material"]} {existing["Slurm_job"]} {sha(manifest)}').strip();existing['archive_job']=int(response.split(';')[0]);save();print(json.dumps(dict(material=row['material'],archive_job=existing['archive_job'])),flush=True)
if __name__=='__main__':main()
