"""Run sequential GPU tasks from one persistent manifest per allocated worker."""
import hashlib,json,os,subprocess,time,zipfile
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path("<MAIN_SERVER_ROOT>/sei_inverse_design")
QUEUE=ROOT/"deployment/carbonate_kfine_idle_GPU_20261121"
STATE=ROOT/"campaigns/sei_continuous_GPU_20261116"
ALLOWED={"POSCAR","CONTCAR","INCAR","KPOINTS","OUTCAR","OSZICAR","vasprun.xml","vasp.stdout","vasp.stderr","GPU_backend.json","completed.json","input_text_encoding.json","resident_memory_samples.json","MPI_transport.json"}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
 tmp=p.with_suffix(".tmp");tmp.write_text(json.dumps(v,indent=2),encoding="utf-8")
 for attempt in range(20):
  try:tmp.replace(p);return
  except PermissionError:
   if attempt==19:raise
   time.sleep(.01)

def audit_interrupted_claims():
 pending=[]
 for p in STATE.glob('*/status.json'):
  row=json.loads(p.read_bytes())
  if not row.get('finished_utc'):pending.append((p,row))
 jobs=sorted({str(row['worker_job']) for _,row in pending})
 if not jobs:return
 result=subprocess.run(['sacct','-X','-n','-P','-j',','.join(jobs),'-o','JobIDRaw,State,ExitCode'],capture_output=True,text=True)
 if result.returncode:return
 rows={v[0]:v[1:] for line in result.stdout.splitlines() if len(v:=line.strip().split('|'))>=3}
 terminal={'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}
 for path,row in pending:
  proof=rows.get(str(row['worker_job']))
  if proof and proof[0].split()[0] in terminal:
   row.update(stage='interrupted_worker_requires_cause_review',scheduler_terminal_proof=proof,finished_utc=datetime.now(timezone.utc).isoformat())
   # Only close an abandoned claim; preserve raw data and never retry automatically.
   save(path,row)
def archive(task,work,dest):
 package=ROOT/"deployment"/task["package"];cfg=json.loads((package/"manifest.json").read_bytes())
 selected=[package/"manifest.json",Path(__file__)]
 if (dest/'driver_resources.txt').exists():selected.append(dest/'driver_resources.txt')
 selected.extend(package/n for n in cfg["files"])
 if work.exists():
  selected.extend(p for p in work.iterdir() if p.is_file() and p.suffix in (".json",".py"))
  selected.extend(p for p in work.glob("*/*") if p.is_file() and p.name in ALLOWED)
 target=dest/"public_raw.zip";pending=target.with_suffix(".partial")
 with zipfile.ZipFile(pending,"x",zipfile.ZIP_DEFLATED) as z:
  for p in sorted(set(selected)):
   if p.name in {"POTCAR","WAVECAR","CHG","CHGCAR","WAVEDER"}:raise ValueError("Private artifact")
   z.write(p,p.relative_to(ROOT))
 pending.replace(target)
 return dict(path=str(target.relative_to(ROOT)),bytes=target.stat().st_size,sha256=sha(target))
def main():
 if not os.getenv("SLURM_JOB_ID") or not os.getenv("CUDA_VISIBLE_DEVICES"):raise RuntimeError("Slurm GPU required")
 STATE.mkdir(parents=True,exist_ok=True);worker=os.environ["SLURM_JOB_ID"];last_audit=0
 while True:
  tasks=json.loads((QUEUE/"tasks.json").read_bytes())["tasks"];task=None;waiting=False;blocked=None
  for candidate in tasks:
   dest=STATE/candidate["id"]
   if dest.exists():continue
   dependency=candidate.get('depends_on')
   blocked=None
   if dependency:
    status=STATE/dependency/'status.json'
    if not status.exists():waiting=True;continue
    previous=json.loads(status.read_bytes())
    if not previous.get('finished_utc'):waiting=True;continue
    if previous.get('exit_code')!=0 or previous.get('stage')!='driver_finished':blocked=dependency
   try:dest.mkdir()
   except FileExistsError:continue
   task=candidate;break
  if task is None:
   if waiting:
    if time.monotonic()-last_audit>60:audit_interrupted_claims();last_audit=time.monotonic()
    time.sleep(5);continue
   return
  record=dict(task=task,worker_job=worker,node=os.environ.get("SLURMD_NODENAME"),GPU=os.environ["CUDA_VISIBLE_DEVICES"],started_utc=datetime.now(timezone.utc).isoformat(),stage="claimed",scientific_admission=False)
  save(dest/"status.json",record)
  if blocked:
   record.update(stage='blocked_on_failed_reference_requires_cause_review',failed_dependency=blocked,finished_utc=datetime.now(timezone.utc).isoformat())
   save(dest/'status.json',record);continue
  package=ROOT/"deployment"/task["package"]
  env=os.environ.copy();env.update(SLURM_ARRAY_TASK_ID=str(task["index"]),SEI_CONTINUOUS_TASK_ID=task["id"])
  config=json.loads((package/"manifest.json").read_bytes())
  work=ROOT/"campaigns"/task["package"]/config["materials"][task["index"]]["case"]/("job_"+worker)
  try:
   if sha(package/"manifest.json")!=task["manifest_sha256"]:raise ValueError("Task manifest changed")
   command=[str(ROOT/"runtime/chunked_recovery_env_v3/bin/python"),str(package/task["driver"])]
   if Path('/usr/bin/time').is_file():
    command=['/usr/bin/time','-v','-o',str(dest/'driver_resources.txt'),*command]
    record['per_driver_resource_accounting']='GNU time verbose; retained in public raw archive'
   with (dest/"driver.log").open("wb") as log:
    result=subprocess.run(command,env=env,stdout=log,stderr=subprocess.STDOUT)
   record["exit_code"]=result.returncode
   record["stage"]="driver_finished" if result.returncode==0 else "failed_requires_cause_review"
   if (work/"status.json").exists():record["scientific_worker_status"]=json.loads((work/"status.json").read_bytes())
  except Exception as exc:
   record.update(stage="failed_requires_cause_review",error=str(exc))
  try:record["raw_archive"]=archive(task,work,dest)
  except Exception as exc:record["archive_error"]=str(exc)
  record["finished_utc"]=datetime.now(timezone.utc).isoformat()
  save(dest/"status.json",record)
if __name__=="__main__":main()
