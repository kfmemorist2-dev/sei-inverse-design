"""Replace only pending GPU array members with shared-node allocations."""
import hashlib,json,re,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
JOBS=[195888,195922,195921,195887,195977,195978,195979,195881,195923]
REMOTE="<HPC_ROOT>/sei_inverse_design"
def ssh(command):
 return subprocess.check_output(["ssh","-o","BatchMode=yes","battery-server",command],text=True).strip()
def main():
 for job in JOBS:
  matches=[]
  for path in (ROOT/"results").glob("*submission*.json"):
   try:r=json.loads(path.read_bytes())
   except (ValueError,UnicodeError):continue
   if isinstance(r,dict) and r.get("job")==job:matches.append((path,r))
  if len(matches)!=1:raise ValueError(f"Ambiguous receipt {job}")
  path,receipt=matches[0]
  rows=ssh(f"squeue --array -h -j {job} -o '%F|%K|%T'").splitlines()
  indices=sorted(int(x.split("|")[1]) for x in rows if x.split("|")[2]=="PENDING")
  if not indices:continue
  state=ssh(f"scontrol show job -o {job}_{indices[0]}")
  command=re.search(r"Command=(\S+)",state).group(1)
  script=ssh("cat "+command)
  original=ROOT/"results"/f"shared_gpu_original_{job}.sbatch"
  original.write_text(script+"\n",encoding="utf-8",newline="\n")
  lines=[x for x in script.splitlines() if not re.match(r"#SBATCH --(exclusive|exclude|nodelist|nice|array)(=|\s|$)",x)]
  lines[1:1]=["#SBATCH --nice=0","#SBATCH --array="+",".join(map(str,indices))+"%6"]
  target=ROOT/"scripts"/f"shared_GPU_replacement_{job}_20261112.sbatch"
  target.write_text("\n".join(lines)+"\n",encoding="utf-8",newline="\n")
  subprocess.run(["scp","-q",str(target),f"battery-server:{REMOTE}/scripts/"],check=True)
  newjob=int(ssh(f"sbatch --hold --parsable {REMOTE}/scripts/{target.name}"))
  replacement=dict(job=newjob,previous_job=job,indices=indices,sbatch_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),eligible_nodes=["gpu01","gpu02","gpu03","gpu04"],shared_node=True)
  # Held replacement is recoverable even if later cancellation or release fails.
  journal=ROOT/"results"/f"shared_GPU_replacement_{job}_20261112.json"
  journal.write_text(json.dumps(replacement,indent=2),encoding="utf-8")
  current=ssh(f"squeue --array -h -j {job} -o '%F|%K|%T'").splitlines()
  actual={int(x.split("|")[1]):x.split("|")[2] for x in current}
  if any(actual.get(i)!="PENDING" for i in indices):raise ValueError("Source member changed state; replacement remains held")
  ssh("scancel "+" ".join(f"{job}_{i}" for i in indices))
  if any(x.split("|")[2]!="PENDING" for x in rows):
   receipt.setdefault("scheduler_replacements",[]).append(replacement)
  else:
   receipt.setdefault("previous_submissions",[]).append(dict(job=job,array=receipt.get("array"),sbatch_sha256=receipt.get("sbatch_sha256")))
   receipt.update(job=newjob,sbatch_sha256=replacement["sbatch_sha256"],array=",".join(map(str,indices))+"%6")
  receipt["eligible_nodes"]=replacement["eligible_nodes"]
  path.write_text(json.dumps(receipt,indent=2),encoding="utf-8")
  ssh(f"scontrol release {newjob}")
  print(json.dumps(replacement),flush=True)
if __name__=="__main__":main()
