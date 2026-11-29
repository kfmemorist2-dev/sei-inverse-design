"""Move only a proven unstarted queue controller to an idle approved P40."""
from pathlib import Path
import hashlib
import json
import shlex
import subprocess

ROOT=Path(__file__).resolve().parents[1]


def main():
    output=ROOT/'results/LiF_pending_to_P40_migration_v1.json'
    if output.exists():raise ValueError('Migration recorded: inspect the existing destination, never relaunch blindly')
    package=ROOT/'deployment/LiF_frozen_checks_v1';digest=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest()
    key=['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes']
    def ssh(host,code,options=[]):
        result=subprocess.run(['ssh',*options,'-o','BatchMode=yes',host,'/usr/bin/python3 -'],input=code,text=True,capture_output=True)
        if result.returncode:raise RuntimeError(host+' metadata guard failed before destination launch: '+result.stderr)
        return result.stdout
    target='LiF_frozen_checks_P40_v1_20261106'
    preflight=f'''
from pathlib import Path
import hashlib,json,subprocess
r=Path('<P40_ROOT>/sei_inverse_design');p=r/'deployment/LiF_frozen_checks_v1'
assert hashlib.sha256((p/'manifest.json').read_bytes()).hexdigest()=={digest!r}
c=json.loads((p/'manifest.json').read_text())
for name,h in c['files'].items():assert hashlib.sha256((p/name).read_bytes()).hexdigest()==h
assert not (r/'queue/{target}').exists()
assert (r/'runtime/private_PAW_supplement_v1/combined/Li_sv_F/POTCAR').is_file()
s=subprocess.check_output(['nvidia-smi','--id=0','--query-gpu=uuid,memory.used,temperature.gpu','--format=csv,noheader,nounits'],text=True)
f=[v.strip() for v in s.split(',')];assert int(f[1])<256 and int(f[2])<78
print(json.dumps(dict(target_GPU=s.strip(),manifest_sha256={digest!r})))
'''
    destination=json.loads(ssh('aiuser@<GPU_NODE_P40>',preflight))
    stop=f'''
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,os,signal,time
r=Path('<V100_ROOT>/sei_inverse_design');job='LiF_frozen_checks_V100_v1_20261106';q=r/'queue'/job;pid=2540908
assert hashlib.sha256((r/'deployment/LiF_frozen_checks_v1/manifest.json').read_bytes()).hexdigest()=={digest!r}
p=Path('/proc')/str(pid);assert p.stat().st_uid==os.getuid()
assert job in (p/'cmdline').read_bytes().decode().replace('\\x00',' ')
before=json.loads((q/'status.json').read_text());assert before['pid']==pid and before['stage']=='waiting_for_GPU_lock'
paused=False
try:
 os.kill(pid,signal.SIGSTOP);paused=True
 current=json.loads((q/'status.json').read_text());assert current['stage']=='waiting_for_GPU_lock'
 assert not (q/'provenance.json').exists() and not list(q.glob('*_raw.zip'))
 assert not (r/'campaigns/dedicated_charged_endpoints_v1'/job).exists()
 assert not (p/'task'/str(pid)/'children').read_text().strip()
 claim=dict(source_job=job,source_pid=pid,source_status_before=before,destination_job={target!r},
  package_manifest_sha256={digest!r},no_scientific_calls_started=True,created_utc=datetime.now(timezone.utc).isoformat())
 (q/'migration_to_P40_v1.json').write_text(json.dumps(claim,indent=2))
 os.kill(pid,signal.SIGTERM);os.kill(pid,signal.SIGCONT)
 terminal=False
 for attempt in range(50):
  if not p.exists() or ') Z' in (p/'stat').read_text():terminal=True;break
  time.sleep(.1)
 assert terminal,'Source termination not confirmed; destination must not launch'
 paused=False;current.update(stage='migrated_before_any_DFT',destination_job={target!r})
 tmp=q/'status.json.tmp';tmp.write_text(json.dumps(current,indent=2));tmp.replace(q/'status.json')
 print(json.dumps(claim))
finally:
 if paused and p.exists():
  try:os.kill(pid,signal.SIGCONT)
  except ProcessLookupError:pass
'''
    claim=json.loads(ssh('compute@<GPU_NODE_V100>',stop,key))
    receipt=dict(source=claim,destination_preflight=destination,destination_job=target,destination_launch_requested=False)
    output.write_text(json.dumps(receipt,indent=2))
    remote='<P40_ROOT>/sei_inverse_design'
    args=['runtime/p40_CPU_portable_v1_20261105/bin/python',remote+'/scripts/queue_LiF_frozen_P40_v1.py',
        '--project',remote,'--job',target,'--package','LiF_frozen_checks_v1','--host-kind','p40','--gpu','0']
    command='cd '+shlex.quote(remote)+' || exit 2\n'+'test ! -e queue/'+target+' || exit 3\n'+'nohup '+shlex.join(args)+' > queue/'+target+'.launcher.log 2>&1 < /dev/null &\n'
    subprocess.run(['ssh','-o','BatchMode=yes','aiuser@<GPU_NODE_P40>',command],check=True,capture_output=True,text=True)
    receipt['destination_launch_requested']=True;output.write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))


if __name__=='__main__':main()
