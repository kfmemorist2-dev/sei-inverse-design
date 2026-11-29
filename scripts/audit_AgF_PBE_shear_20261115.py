"""Collect and replay actual AgF static shear energy controls."""
import json,hashlib,subprocess,zipfile,io,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.io import read
from audit_closed_level1_GPU_case_v1 import same_geometry
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()

def static_geometry(tree, signature=None):
 structure=tree.find("calculation/structure")
 symbols=[i.findtext("c").strip() for i in tree.findall("atominfo/array[@name='atoms']/set/rc")]
 cell=[np.fromstring(v.text,sep=" ") for v in structure.findall("crystal/varray[@name='basis']/v")]
 frac=[np.fromstring(v.text,sep=" ") for v in structure.findall("varray[@name='positions']/v")]
 expected=["Ag","F"] if signature is None else [row["element"] for row in signature for _ in range(row["atomspertype"])]
 assert symbols==expected and np.asarray(cell).shape==(3,3) and np.asarray(frac).shape==(len(symbols),3)
 return Atoms(symbols,cell=cell,scaled_positions=frac,pbc=True)

def audit_points(package, out, jobs, *, collect=False, expected_array=None, retain_observables=False, retain_energy_e0=False):
 cfg=json.loads((package/"manifest.json").read_bytes());out.mkdir(exist_ok=True);rows=[]
 if len(jobs)!=len(cfg["materials"]) or len(set(jobs))!=len(jobs):
  raise ValueError("Expected one distinct closed Slurm job per frozen point")
 for index,job in enumerate(jobs):
  for suffix in ("json","zip"):
   p=out/f"job{job}.{suffix}"
   if not p.exists():
    if not collect:raise FileNotFoundError(p)
    subprocess.run(["scp","-q",f"battery-server:<HPC_ROOT>/sei_inverse_design/bundles/{cfg['case']}/{p.name}",str(p)],check=True)
  receipt=json.loads((out/f"job{job}.json").read_bytes());path=out/f"job{job}.zip";entry=cfg["materials"][index]
  assert receipt["source_job"]==job and receipt["index"]==index and receipt["worker_exit_code"]==0
  if expected_array is not None and receipt["array_job"]!=expected_array:
   raise ValueError("Raw receipt does not identify the expected Slurm array")
  assert path.stat().st_size==receipt["bytes"] and sha(path.read_bytes())==receipt["sha256"]
  with zipfile.ZipFile(path) as z:
   assert z.read(f"deployment/{cfg['case']}/manifest.json")==(package/"manifest.json").read_bytes()
   for n,h in cfg["files"].items():assert sha(z.read(f"deployment/{cfg['case']}/"+n))==h
   prefix=f"campaigns/{cfg['case']}/{entry['case']}/job_{job}/";leaf=prefix+"static/"
   xml=z.read(leaf+"vasprun.xml");tree=ET.fromstring(xml)
   signature=entry.get("expected_PAW_signature",cfg.get("expected_PAW_signature"))
   require_same_paw(xml,signature);require_normal_gpu_termination(z.read(leaf+"OUTCAR"),z.read(leaf+"vasp.stdout"))
   def p(k):return tree.find(f"parameters//i[@name='{k}']").text.strip()
   runtime_parameters=entry.get("runtime_parameters",dict(NELECT=18,ENMAX=entry["ENCUT_eV"],EDIFF=1e-8,IBRION=-1,NSW=0,ISPIN=1))
   for k,v in runtime_parameters.items():assert float(p(k))==v
   mesh=list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()));assert mesh==entry["mesh"]
   steps=tree.findall("calculation");assert len(steps)==1 and 0<len(steps[0].findall("scstep"))<int(p("NELM"))
   poscar=entry.get("POSCAR",f"{entry['case']}/POSCAR")
   atoms=static_geometry(tree,signature);same_geometry(atoms,read(package/poscar,format="vasp"))
   same_geometry(atoms,read(io.StringIO(z.read(leaf+"CONTCAR").decode()),format="vasp"))
   energy=float(steps[0].find("energy/i[@name='e_fr_energy']").text)
   energy_e0=float(steps[0].find("energy/i[@name='e_0_energy']").text)
   if not np.isfinite([energy,energy_e0]).all():raise ValueError("Incomplete static energies")
   report=json.loads(z.read(prefix+"result.json"));assert report["XML_sha256"]==sha(xml) and abs(report["actual_free_energy_eV"]-energy)<1e-8
   backend=json.loads(z.read(leaf+"GPU_backend.json"));assert backend["Slurm_job_id"]==str(job) and not backend["CPU_fallback_allowed"] and backend["binary_sha256"]==cfg["required_GPU_binary_sha256"]
   row=dict(source_job=job,entry=entry,free_energy_eV=energy,volume_A3=atoms.get_volume(),XML_sha256=sha(xml))
   if retain_energy_e0:row['energy_e0_eV']=energy_e0
   if retain_observables:
    if [p(k) for k in ("GGA","LHFCALC","LDAU","LSORBIT","LNONCOLLINEAR")]!=["PE","F","F","F","F"]:
     raise ValueError("Effective Hamiltonian differs from scalar PBE")
    stress=-.1*np.array([np.fromstring(v.text,sep=" ") for v in steps[0].findall("varray[@name='stress']/v")])
    forces=np.array([np.fromstring(v.text,sep=" ") for v in steps[0].findall("varray[@name='forces']/v")])
    if stress.shape!=(3,3) or forces.shape!=(len(atoms),3) or not np.isfinite(stress).all() or not np.isfinite(forces).all():
     raise ValueError("Archived force or stress tensor is incomplete")
    row.update(Cauchy_tensile_GPa=stress.tolist(),max_force_eV_A=float(np.linalg.norm(forces,axis=1).max()),
               source_archive_sha256=receipt["sha256"])
   rows.append(row)
 return rows


def replay(*,collect=False):
 package=ROOT/"deployment/AgF_PBE_shear_controls_GPU_v1"
 jobs=[196043,196044,196045,196046,196047,196048,196049,196055,196058,196059,195895]
 out=ROOT/"results/AgF_PBE_shear_raw_20261115"
 rows=audit_points(package,out,jobs,collect=collect,expected_array=195895)
 curvatures=[]
 for group in ("reference","cutoff","mesh"):
  vals={x["entry"]["amplitude"]:x for x in rows if x["entry"]["group"]==group}
  for amplitude in (.005,.01):
   if amplitude not in vals:continue
   difference=vals[amplitude]["free_energy_eV"]+vals[-amplitude]["free_energy_eV"]-2*vals[0.]["free_energy_eV"]
   curvatures.append(dict(group=group,amplitude=amplitude,symmetric_second_energy_difference_eV=difference,energy_curvature_eV=difference/amplitude**2))
 return dict(raw_calls=rows,curvatures=curvatures,full_elastic_tensor_admitted=False)

def main():
 result=replay(collect=True)
 out=ROOT/"results/AgF_PBE_shear_raw_20261115"
 (out/"raw_audit.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
 print(json.dumps(result["curvatures"]))
if __name__=="__main__":main()
