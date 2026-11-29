"""Replay closed chunks of two failed carbonate strain jobs."""
import json,zipfile
from pathlib import Path
from audit_carbonate_chunked_pilot_v3 import ROOT,source_preflight,audit_leaf,sha
def main():
 package,cfg,source=source_preflight()
 reports=[]
 out=ROOT/"results/carbonate_failed_chunk_seed_audits_20261114"
 out.mkdir(exist_ok=True)
 for job,index in ((196482,18),(196490,22)):
  folder=ROOT/"results/failed_carbonate_chunks_20261114"
  receipt=json.loads((folder/f"job{job}.json").read_bytes())
  path=folder/f"job{job}.zip"
  if path.stat().st_size!=receipt["bytes"] or sha(path.read_bytes())!=receipt["sha256"]:
   raise ValueError("Archive identity differs")
  prefix=f"campaigns/{cfg['case']}/point_{index:02d}/job_{job}/"
  position=(package/cfg["points"][index]["POSCAR_file"]).read_bytes()
  checks=[]
  with zipfile.ZipFile(path) as z:
   rows=json.loads(z.read(prefix+"partial_result.json"))["points"]
   for number,reported in enumerate(rows,1):
    label=f"relax_chunk_{number:02d}"
    if reported["label"]!=label:raise ValueError("Unexpected closed sequence")
    actual,proof,position=audit_leaf(z,prefix+label+"/",position,True,package,cfg,job,index)
    if any(actual[k]!=reported[k] for k in actual):raise ValueError("Closed output differs")
    checks.append(dict(actual,**proof))
  seed=out/f"point_{index:02d}_last_closed_CONTCAR"
  seed.write_bytes(position)
  report=dict(source_job=job,index=index,source_archive_sha256=receipt["sha256"],
              closed_chunks=checks,restart_seed=seed.relative_to(ROOT).as_posix(),
              restart_seed_sha256=sha(position),geometry_only_restart=True,
              incomplete_call_values_admitted=False,final_force_accepted=False)
  (out/f"point_{index:02d}.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
  reports.append(dict(index=index,closed_chunks=len(checks),last_force=checks[-1]["max_force_eV_A"]))
 print(json.dumps(reports))
if __name__=="__main__":main()
