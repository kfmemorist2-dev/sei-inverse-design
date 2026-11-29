"""Replay the actual dual-GPU gamma phosphate capacity call."""
import json,zipfile,hashlib,io,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from ase.io import read
from audit_closed_level1_GPU_case_v1 import same_geometry
from neb_raw_identity_contract import paw_signature,require_same_paw,require_normal_gpu_termination
from vasp_runtime_precision_contract import require_actual_ediff
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 folder=ROOT/"results/gamma_dual_TCP_raw_20261115"
 receipt=json.loads((folder/"receipt195925.json").read_bytes());path=folder/"archive195925.zip"
 assert path.stat().st_size==receipt["bytes"] and sha(path.read_bytes())==receipt["sha256"]
 case="gamma_Li3PO4_charged_capacity_dual_TCP_GPU_v4";package=ROOT/"deployment"/case
 cfg=json.loads((package/"manifest.json").read_bytes())
 with zipfile.ZipFile(path) as z:
  prefix=f"campaigns/{case}/job_195924/";leaf=prefix+"initial_static/"
  assert z.read(f"deployment/{case}/manifest.json")==(package/"manifest.json").read_bytes()
  for n,h in cfg["files"].items():assert sha(z.read(f"deployment/{case}/"+n))==h
  xml=z.read(leaf+"vasprun.xml");tree=ET.fromstring(xml)
  signature=paw_signature((package/"source_parent_vasprun.xml").read_bytes())
  model=read(package/"initial_static/POSCAR",format="vasp")
  signature=[dict(v,atomspertype=model.get_chemical_symbols().count(v["element"])) for v in signature]
  require_same_paw(xml,signature);out=z.read(leaf+"OUTCAR");stdout=z.read(leaf+"vasp.stdout")
  require_normal_gpu_termination(out,stdout)
  def p(k):return tree.find(f"parameters//i[@name='{k}']").text.strip()
  require_actual_ediff(out,1e-8,p("EDIFF"))
  for k,v in dict(ENMAX=1050,NELECT=606,NSW=0,IBRION=-1,ISIF=2,ISYM=0,ISPIN=1,NELM=220,ISMEAR=0,SIGMA=.05).items():assert float(p(k))==v,(k,p(k))
  assert p("GGA").upper()=="PE"
  assert all(p(k).upper() in ("F","FALSE",".FALSE.") for k in ("LHFCALC","LDAU","LSORBIT","LNONCOLLINEAR"))
  steps=tree.findall("calculation");assert len(steps)==1 and 0<len(steps[0].findall("scstep"))<220
  mesh=list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()));assert mesh==[4,4,4]
  atoms=read(io.BytesIO(xml),format="vasp-xml")
  same_geometry(atoms,read(package/"initial_static/POSCAR",format="vasp"))
  same_geometry(atoms,read(io.StringIO(z.read(leaf+"CONTCAR").decode()),format="vasp"))
  assert len(atoms)==127 and np.isfinite(atoms.get_forces()).all()
  energy=float(steps[0].find("energy/i[@name='e_0_energy']").text)
  row=json.loads(z.read(prefix+"result.json"))["calls"]["initial_static"]
  assert row["XML_sha256"]==sha(xml) and abs(energy-row["energy_eV"])<1e-8
  backend=json.loads(z.read(leaf+"GPU_backend.json"))
  assert backend["Slurm_job_id"]=="195924" and not backend["CPU_fallback_allowed"]
  report=dict(source_job=195924,source_archive_sha256=receipt["sha256"],XML_sha256=sha(xml),SCF_iterations=len(steps[0].findall("scstep")),static_energy_eV=energy,atoms=127,NELECT=606,mesh=mesh,static_raw_replay_passed=True,endpoint_relaxed=False,migration_barrier_eV=None)
 (folder/"independent_static_raw_audit.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
 print(json.dumps(report))
if __name__=="__main__":main()

