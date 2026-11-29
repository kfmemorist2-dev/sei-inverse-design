"""Freeze cause-specific repairs for the continuous SEI GPU workers."""
import json,hashlib,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 failures=json.loads((ROOT/"results/cohort_failure_inventory_20261116.json").read_bytes());tasks=[]
 for wave in (4,5):
  old=f"crystal_cohort_level1_GPU_wave{wave}_v1";case=f"sei_cause_repair_wave{wave}_20261116"
  src=ROOT/"deployment"/old;dst=ROOT/"deployment"/case;shutil.copytree(src,dst)
  cfg=json.loads((src/"manifest.json").read_bytes());entries=[]
  for row in failures:
   if row["wave"]!=wave:continue
   e=dict(cfg["materials"][row["index"]])
   e["repair_source"]=row
   e["repair_ALGO"]="All" if "ZHEGV failed" in row.get("fatal_evidence","") else "Normal"
   e["repair_TCP"]="139" in row["error"]
   entries.append(e)
  cfg["materials"]=entries
  runner=dst/"run_crystal_cohort_level1_GPU_v1.py";s=runner.read_text()
  s=s.replace(f"crystal_level1_GPU_wave{wave}_v1",case).replace("NSW=240 if relax","NSW=2 if relax")
  s=s.replace("EDIFF=1e-8","EDIFF=1e-9").replace("ALGO='Normal'","ALGO=entry.get('repair_ALGO','Normal')").replace("POTIM=.2","POTIM=.1")
  s=s.replace("        position=source\n        for index in [1,2]:result,position=point('relax'+str(index),position,cut,mesh,relax=True)","""        position=source
        consecutive=0
        for index in range(1,161):
            result,position=point(f'relax_chunk_{index:03d}',position,cut,mesh,relax=True)
            passed=result['max_force_eV_A']<=.005 and float(abs(np.array(result['stress_GPa'])).max())<=.05
            consecutive=consecutive+1 if passed else 0
            if consecutive>=2:break""")
  s=s.replace("    entry=manifest['materials'][int(os.environ['SLURM_ARRAY_TASK_ID'])]","    entry=manifest['materials'][int(os.environ['SLURM_ARRAY_TASK_ID'])]\n    if entry.get('repair_TCP'):os.environ['SEI_MPI_TCP_DIAGNOSTIC']='1'")
  runner.write_text(s,encoding="utf-8",newline="\n");compile(s,str(runner),"exec")
  helper=dst/"run_bulk_pilot.py";s=helper.read_text()
  needle="            subprocess.run([mpi+'/bin/mpirun',*approval['build']['MPI_launcher_arguments'],str(binary)],"
  replacement="""            arguments=list(approval['build']['MPI_launcher_arguments'])
            if os.environ.get('SEI_MPI_TCP_DIAGNOSTIC')=='1':
                arguments=[v.replace('self,vader','self,tcp') for v in arguments]
                arguments+=['--mca','btl_tcp_if_include','lo']
                (folder/'MPI_transport.json').write_text(json.dumps(arguments))
            subprocess.run([mpi+'/bin/mpirun',*arguments,str(binary)],"""
  assert needle in s;s=s.replace(needle,replacement)
  helper.write_text(s,encoding="utf-8",newline="\n");compile(s,str(helper),"exec")
  cfg["repair_scope"]="fresh convergence scans and bounded cause-specific relaxation; independently reaudited before admission"
  cfg["files"]={p.relative_to(dst).as_posix():sha(p) for p in dst.rglob("*") if p.is_file() and p.name!="manifest.json" and "__pycache__" not in p.parts}
  (dst/"manifest.json").write_text(json.dumps(cfg,indent=2),encoding="utf-8")
  for index,e in enumerate(entries):
   tasks.append(dict(id=f"{case}_{index}",package=case,index=index,driver="run_crystal_cohort_level1_GPU_v1.py",manifest_sha256=sha(dst/"manifest.json"),material=e["case"],cause=e["repair_source"]["error"],remedy=dict(ionic_steps_per_process=2,EDIFF=1e-9,POTIM=.1,ALGO=e["repair_ALGO"],TCP=e["repair_TCP"])))
 # Recover alpha from its original fully audited buckled seed, keeping failed run intact.
 old="alpha_Li3N_buckling_variable_cell_GPU_v1";case="alpha_Li3N_buckled_memory_repair_20261116"
 src=ROOT/"deployment"/old;dst=ROOT/"deployment"/case;shutil.copytree(src,dst)
 cfg=json.loads((src/"manifest.json").read_bytes());cfg["materials"]=cfg["materials"][:1]
 p=dst/"run_crystal_cohort_level1_GPU_v1.py";s=p.read_text().replace(old,case).replace("NSW=8 if relax","NSW=2 if relax").replace("range(1,41)","range(1,161)")
 p.write_text(s,encoding="utf-8",newline="\n")
 cfg["files"]={p.relative_to(dst).as_posix():sha(p) for p in dst.rglob("*") if p.is_file() and p.name!="manifest.json" and "__pycache__" not in p.parts}
 (dst/"manifest.json").write_text(json.dumps(cfg,indent=2),encoding="utf-8")
 tasks.insert(0,dict(id=case,package=case,index=0,driver="run_crystal_cohort_level1_GPU_v1.py",manifest_sha256=sha(dst/"manifest.json"),material="alpha_Li3N_buckled",cause="VASP137 and observed MaxRSS84538308KiB",remedy=dict(ionic_steps_per_process=2,scientific_cutoff_and_kmesh_retained=True)))
 queue=ROOT/"deployment/sei_continuous_GPU_20261116";queue.mkdir()
 (queue/"tasks.json").write_text(json.dumps(dict(tasks=tasks),indent=2),encoding="utf-8")
 print("Prepared",len(tasks),"cause-specific calculations")
if __name__=="__main__":main()
