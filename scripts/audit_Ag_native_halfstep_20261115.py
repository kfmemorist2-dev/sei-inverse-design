"""Bind actual Ag native half-step output to original reference and submission."""
import json,hashlib,sys,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from pymatgen.io.vasp import Incar
from native_elastic_contract import read_native_tensor,assess_tensor
from neb_raw_identity_contract import require_same_paw,paw_signature,require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def replay():
 p=ROOT/"results/Ag_native_terminal_raw_20261115";package=ROOT/"deployment/Ag_native_GPU_halfstep_QA_v1"
 cfg=json.loads((package/"manifest.json").read_bytes());sub=json.loads((ROOT/"results/Ag_native_restart_submission_v2.json").read_bytes())
 assert sha(package/"manifest.json")==sub["package_manifest_sha256"]
 for n,h in cfg["files"].items():assert sha(package/n)==h
 assert sha(p/"controller_executed_script.py")==sub["worker_sha256"]
 state=json.loads((p/"controller_status.json").read_bytes());prov=json.loads((p/"controller_provenance.json").read_bytes())
 backend=json.loads((p/"controller_backend_approval.json").read_bytes())
 assert state["pid"]==sub["controller_pid"] and state["stage"]=="native_elastic_halfstep_QA_complete"
 assert state["physical_gpu"]==1 and not state["CPU_scientific_fallback"]
 assert prov["package"]==cfg and prov["GPU_UUID"]==state["GPU_UUID"]
 assert backend["accepted"] and backend["host_kind"]=="v100" and len(backend["binary_sha256"])==64
 row=json.loads((p/"completed.json").read_bytes());ref=package/"Ag/reference_CPU_OUTCAR";xml=package/"Ag/reference_CPU_vasprun.xml"
 record=row["source_record"]
 assert sha(ref)==record["source_CPU_OUTCAR_sha256"] and sha(xml)==record["source_CPU_XML_sha256"]
 require_same_paw((p/"vasprun.xml").read_bytes(),paw_signature(xml.read_bytes()))
 require_normal_gpu_termination((p/"OUTCAR").read_bytes(),(p/"vasp.stdout").read_bytes())
 assert (p/"POSCAR").read_bytes().replace(b'\r\n',b'\n')==(package/"Ag/POSCAR").read_bytes().replace(b'\r\n',b'\n')
 assert Incar.from_file(p/"INCAR")==Incar.from_file(package/"Ag/INCAR")
 assert (p/"KPOINTS").read_bytes().replace(b'\r\n',b'\n')==(package/"Ag/KPOINTS").read_bytes().replace(b'\r\n',b'\n')
 tree=ET.parse(p/"vasprun.xml")
 assert float(tree.find("parameters//i[@name='POTIM']").text)==.0075
 q=charge_and_result(p);assert q["NELECT"]==11 and q["charge_e"]==0
 tensor=read_native_tensor(p/"OUTCAR");reference=read_native_tensor(ref)
 assert np.allclose(reference,record["reference_Cij_GPa"],atol=1e-8,rtol=0)
 comparison=assess_tensor(reference,tensor,cfg["native_tensor_relative_limit"],cfg["native_tensor_maximum_absolute_limit_GPa"],denominator=cfg.get("native_tensor_difference_denominator","result"))
 assert comparison==row["native_tensor_comparison"] and comparison["accepted"]
 result=dict(native_halfstep_raw_comparison_passed=True,comparison=comparison,actual_Cij_GPa=tensor.tolist(),reference_OUTCAR_sha256=sha(ref),actual_OUTCAR_sha256=sha(p/"OUTCAR"),worker_sha256=sha(p/"controller_executed_script.py"),package_manifest_sha256=sha(package/"manifest.json"),full_phonon_stability_verified=False,complete_elastic_precision_verified=False,multiobjective_ranking_admitted=False)
 return result

def main():
 p=ROOT/"results/Ag_native_terminal_raw_20261115"
 result=replay()
 (p/"halfstep_source_bound_audit.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
 print(json.dumps(result))
if __name__=="__main__":main()

