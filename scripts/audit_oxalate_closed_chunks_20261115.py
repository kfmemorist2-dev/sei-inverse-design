"""Replay closed oxalate chunks and freeze the last complete restart geometry."""
import json,zipfile
from pathlib import Path
import numpy as np
from pymatgen.io.vasp import Incar
from audit_oxalate_isolated_Level1_v2 import ROOT,CASE,source_preflight,audit_leaf,sha
def main():
 package,cfg,original,submitted=source_preflight()
 receipt=json.loads((ROOT/"results/isolated_recovery_v2_raw_evidence/archive195744/collection_receipt.json").read_bytes())
 path=ROOT/receipt["local_file"]
 if path.stat().st_size!=receipt["bytes"] or sha(path.read_bytes())!=receipt["sha256"]:raise ValueError("Archive changed")
 job=195743;entry=cfg["source_case"];prefix=f"campaigns/{CASE}/{entry['case']}/job_{job}/"
 position=(package/"restart_seed_POSCAR").read_bytes();checks=[];consecutive=0
 with zipfile.ZipFile(path) as z:
  state=json.loads(z.read(prefix+"status.json"))
  if state["stage"]!="requires_further_parent_relaxation" or state["source"]!=entry:raise ValueError("Unexpected terminal branch")
  if z.read(prefix+"executed_driver.py")!=(package/"run_oxalate_Level1_8step_isolated_GPU_v2.py").read_bytes():raise ValueError("Driver differs")
  rows=json.loads(z.read(prefix+"partial_result.json"))["points"]
  if len(rows)!=64:raise ValueError("Expected64 chunks")
  for i,saved in enumerate(rows,1):
   label=f"relax_chunk_{i:02d}"
   if saved["label"]!=label:raise ValueError("Sequence differs")
   inc=Incar.from_file(package/"template_INCAR");inc.update(ENCUT=1050,IBRION=2,ISIF=3,NSW=8)
   value,proof,atoms,cont,tree=audit_leaf(z,prefix+label+"/",position,inc,cfg["selected_kmesh"],cfg,job,True)
   for k in ("XML_sha256","CONTCAR_sha256","POSCAR_sha256","INCAR_sha256"):
    if proof[k]!=saved[k]:raise ValueError("Raw hash differs")
   if abs(value["energy_eV"]-saved["energy_eV"])>1e-7 or abs(value["max_force_eV_A"]-saved["max_force_eV_A"])>1e-7 or not np.allclose(value["stress_GPa"],saved["stress_GPa"],atol=1e-7,rtol=0):raise ValueError("Actual derivatives differ")
   passed=value["max_force_eV_A"]<=.005 and abs(np.asarray(value["stress_GPa"])).max()<=.05
   consecutive=consecutive+1 if passed else 0
   if consecutive>=2:raise ValueError("Should have stopped earlier")
   checks.append(dict(label=label,**value,**proof));position=cont
 out=ROOT/"results/oxalate_closed_chunk_restart_audit_20261115";out.mkdir(exist_ok=True)
 (out/"restart_POSCAR").write_bytes(position)
 r=dict(source_job=job,source_archive_sha256=receipt["sha256"],closed_chunks=checks,restart_sha256=sha(position),consecutive_parent_gates=consecutive,geometry_only_restart=True,independent_final_static_closed=False)
 (out/"analysis.json").write_text(json.dumps(r,indent=2),encoding="utf-8")
 print(json.dumps(dict(chunks=len(checks),consecutive=consecutive,last_force=checks[-1]["max_force_eV_A"])))
if __name__=="__main__":main()
