"""Independently audit fixed-geometry Cu spin probes from repaired archives."""
import io,json,zipfile,hashlib,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from ase.io import read
from pymatgen.io.vasp import Incar
from audit_closed_level1_GPU_case_v1 import same_geometry
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from gamma_mesh_contract import unshifted_gamma_mesh
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 package=ROOT/"deployment/cu_crystal_spin_probe_GPU_v1"
 cfg=json.loads((package/"manifest.json").read_bytes())
 for name,digest in cfg["files"].items():
  if sha((package/name).read_bytes())!=digest:raise ValueError("Frozen input changed")
 folder=ROOT/"results/cu_repaired_archives_20261114";reports=[]
 for row in json.loads((folder/"closure_inventory.json").read_bytes()):
  job=row["source_job"];entry=cfg["materials"][row["index"]]
  path=folder/f"job{job}.zip";receipt=json.loads(path.with_suffix(".json").read_bytes())
  if sha(path.read_bytes())!=receipt["sha256"] or path.stat().st_size!=receipt["bytes"]:raise ValueError("Transfer differs")
  prefix=f"campaigns/{package.name}/{entry['case']}/job_{job}/"
  source=read(package/entry["case"]/"POSCAR",format="vasp");elements=source.get_chemical_symbols()
  signature=[dict(atomspertype=elements.count(e),element=e,valence=p["ZVAL"],pseudopotential=p["TITEL"]) for e,p in zip(entry["species_order"],entry["PAW_metadata"])]
  checked={}
  with zipfile.ZipFile(path) as z:
   status=json.loads(z.read(prefix+"status.json"))
   if status["source"]!=entry or status["package_manifest_sha256"]!=sha((package/"manifest.json").read_bytes()):raise ValueError("Worker source differs")
   if z.read(prefix+"executed_driver.py")!=(package/"run_cu_crystal_spin_probe_GPU_v1.py").read_bytes():raise ValueError("Driver changed")
   reported=json.loads(z.read(prefix+"partial_result.json"))
   if set(reported)!=set(entry["probes"]):raise ValueError("Missing spin probe")
   for label,moments in entry["probes"].items():
    leaf=prefix+label+"/";xml=z.read(leaf+"vasprun.xml");tree=ET.fromstring(xml)
    require_same_paw(xml,signature);require_normal_gpu_termination(z.read(leaf+"OUTCAR"),z.read(leaf+"vasp.stdout"))
    if sha(xml)!=reported[label]["XML_sha256"] or not reported[label]["closed"]:raise ValueError("Output differs")
    inc=Incar.from_str(z.read(leaf+"INCAR").decode())
    expected=dict(ENCUT=cfg["ENCUT_eV"],EDIFF=cfg["EDIFF_eV"],ISPIN=1 if moments is None else 2,ISYM=-1,NELECT=entry["NELECT"],IBRION=-1,NSW=0,ISMEAR=0,SIGMA=.05,NELM=180)
    def param(k):return tree.find(f"parameters//i[@name='{k}']").text.strip()
    for k,v in expected.items():
     if inc[k]!=v or float(param("ENMAX" if k=="ENCUT" else k))!=v:raise ValueError("Actual numerical input differs "+k)
    if moments is not None:
     actual=list(map(float,tree.find("parameters//v[@name='MAGMOM']").text.split()))
     if actual!=moments or list(map(float,inc["MAGMOM"]))!=moments:raise ValueError("Magnetic initial state differs")
    if param("GGA").upper()!="PE" or any(param(k).upper() not in ("F","FALSE",".FALSE.") for k in ("LHFCALC","LDAU","LSORBIT","LNONCOLLINEAR")):raise ValueError("Hamiltonian differs")
    mesh=list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))
    if mesh!=entry["kmesh"] or unshifted_gamma_mesh(z.read(leaf+"KPOINTS").decode())!=mesh:raise ValueError("Mesh differs")
    steps=tree.findall("calculation")
    if len(steps)!=1 or not 0<len(steps[0].findall("scstep"))<180:raise ValueError("SCF not closed")
    atoms=read(io.BytesIO(xml),format="vasp-xml")
    same_geometry(atoms,source);same_geometry(read(io.StringIO(z.read(leaf+"CONTCAR").decode()),format="vasp"),source)
    energy=float(steps[0].find("energy/i[@name='e_0_energy']").text)
    if abs(energy-reported[label]["energy_eV"])>1e-7 or not np.isfinite(atoms.get_forces()).all():raise ValueError("Raw energy or force differs")
    backend=json.loads(z.read(leaf+"GPU_backend.json"))
    if backend["Slurm_job_id"]!=str(job) or backend["CPU_fallback_allowed"] or backend["binary_sha256"]!=cfg["required_GPU_binary_sha256"]:raise ValueError("GPU provenance differs")
    checked[label]=dict(energy_eV=energy,XML_sha256=sha(xml),SCF_iterations=len(steps[0].findall("scstep")),ISPIN=expected["ISPIN"])
  minimum=min(v["energy_eV"] for v in checked.values())
  reports.append(dict(source_job=job,case=entry["case"],raw_checks=checked,relative_energy_eV={k:v["energy_eV"]-minimum for k,v in checked.items()},fixed_geometry_spin_probe_only=True,relaxed_magnetic_ground_state_verified=False))
 out=folder/"independent_spin_raw_audit.json"
 out.write_text(json.dumps(reports,indent=2),encoding="utf-8")
 print(json.dumps(dict(cases=len(reports),calls=sum(len(x["raw_checks"]) for x in reports))))
if __name__=="__main__":main()
