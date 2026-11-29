"""Transfer repaired Cu archives and inventory worker closure without admission."""
import hashlib,json,subprocess,zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
JOBS=[196108,196254,196255,196298,196299,196300,196301,196305,196308,196309,196089]
def main():
 out=ROOT/"results/cu_repaired_archives_20261114";out.mkdir(exist_ok=True)
 records=[]
 for index,job in enumerate(JOBS):
  for suffix in ("json","zip"):
   p=out/f"job{job}.{suffix}"
   if not p.exists():
    tmp=p.with_suffix(p.suffix+".partial")
    subprocess.run(["scp","-q",f"battery-server:<HPC_ROOT>/sei_inverse_design/bundles/cu_crystal_spin_probe_GPU_v1/{p.name}",str(tmp)],check=True)
    tmp.replace(p)
  r=json.loads((out/f"job{job}.json").read_bytes());p=out/f"job{job}.zip"
  if (r["source_job"],r["index"],r["archiver_job"])!=(job,index,196545) or p.stat().st_size!=r["bytes"] or hashlib.sha256(p.read_bytes()).hexdigest()!=r["sha256"]:
   raise ValueError("Archive identity differs")
  with zipfile.ZipFile(p) as z:
   statuses=[n for n in z.namelist() if n.endswith("/status.json") and n.startswith("campaigns/")]
   if len(statuses)!=1:raise ValueError("Missing worker status")
   n=statuses[0];s=json.loads(z.read(n));partial=json.loads(z.read(n.replace("status.json","partial_result.json")))
  record=dict(source_job=job,index=index,worker_stage=s["stage"],probes={k:dict(closed=v["closed"],error=v.get("error")) for k,v in partial.items()},archive_sha256=r["sha256"],independent_quantum_admission=False)
  records.append(record);print(json.dumps(record),flush=True)
 (out/"closure_inventory.json").write_text(json.dumps(records,indent=2),encoding="utf-8")
if __name__=="__main__":main()
