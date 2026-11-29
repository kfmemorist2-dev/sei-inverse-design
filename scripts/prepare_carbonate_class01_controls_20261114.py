"""Prepare class0/1 controls using the independently audited endpoint and peak."""
import hashlib,json,shutil,io,subprocess
from pathlib import Path
import zipfile
from ase.io import read
from ase.geometry import find_mic
from prepare_carbonate_class2_frozen_checks_GPU_v1 import main as unused
ROOT=Path(__file__).resolve().parents[1]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 original=(ROOT/"scripts/prepare_carbonate_class2_frozen_checks_GPU_v1.py").read_text()
 for index,job,archivejob in ((0,194928,195761),(1,194941,195762)):
  text=original.replace("job = 194979",f"job = {job}").replace("job194979_archive195763",f"job{job}_archive{archivejob}").replace("carbonate_class2_NEB_actual_raw_audit_v1.json",f"carbonate_class{index}_closed_raw_audit_20261114.json").replace("Li2CO3_class2_VLi_minus1/job_194979",f"Li2CO3_class{index}_VLi_minus1/job_{job}").replace("carbonate_class2_frozen_checks_GPU_v1",f"carbonate_class{index}_frozen_checks_GPU_v1")
  namespace=dict(__name__="prepared_module")
  exec(compile(text,"reused_class2_preparer","exec"),namespace)
  namespace["main"]()
  out=ROOT/f"deployment/carbonate_class{index}_frozen_checks_GPU_v1"
  base=ROOT/"deployment/carbonate_class2_frozen_checks_GPU_v1"
  for p in base.glob("*.py"):
   s=p.read_text().replace("config['source_job']!=194979",f"config['source_job']!={job}")
   (out/p.name).write_text(s,encoding="utf-8",newline="\n")
  parent=ROOT/f"deployment/carbonate_class{index}_NEB_GPU_v1/initial/vasprun.xml"
  shutil.copy2(parent,out/"source_initial_vasprun.xml")
  cfg=json.loads((out/"manifest.json").read_bytes())
  for setting in ("reference","cut1150","kfine"):
   a=read(out/f"{setting}_initial/POSCAR",format="vasp")
   b=read(io.BytesIO(parent.read_bytes()),format="vasp-xml")
   assert a.get_chemical_symbols()==b.get_chemical_symbols()
   assert max(find_mic(a.positions-b.positions,b.cell,pbc=True)[1])<1e-6
  cfg["files"]={p.relative_to(out).as_posix():digest(p) for p in out.rglob("*") if p.is_file() and p.name!="manifest.json"}
  (out/"manifest.json").write_text(json.dumps(cfg,indent=2),encoding="utf-8")
  for kind in ("archive_carbonate_class2_frozen_checks_v1.py","archive_carbonate_class2_frozen_checks_v1.sbatch","carbonate_class2_frozen_checks_GPU_v1.sbatch"):
   name=kind.replace("class2",f"class{index}")
   s=(ROOT/"scripts"/kind).read_text().replace("class2",f"class{index}")
   s="\n".join(line for line in s.splitlines() if not line.startswith(("#SBATCH --exclusive","#SBATCH --exclude","#SBATCH --nice")))
   (ROOT/"scripts"/name).write_text(s+"\n",encoding="utf-8",newline="\n")
  compile((out/"run_carbonate_class2_frozen_checks_GPU_v1.py").read_text(),"driver","exec")
  print(out.name,digest(out/"manifest.json"))
if __name__=="__main__":main()
