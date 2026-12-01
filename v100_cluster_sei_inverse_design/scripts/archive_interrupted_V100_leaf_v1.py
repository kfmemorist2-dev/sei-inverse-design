from pathlib import Path
import os,json,hashlib,zipfile,sys
root=Path('<V100_SERVER_ROOT>/sei_inverse_design');job,leaf,pid=sys.argv[1:];pid=int(pid)
allowed={'Ag_native_halfstep_QA_V100_v1_20261105':('Ag',2505265),'alpha_Li3N_buckling_ionic_relax_V100_v1_20261106':('ionic_relaxation',2697983)}
assert allowed[job]==(leaf,pid) and not Path('/proc',str(pid)).exists()
source=root/'campaigns/dedicated_charged_endpoints_v1'/job/leaf
selected=[source/n for n in ['INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout','input_text_encoding.json'] if (source/n).is_file()]
target=root/'queue'/(job+'_interrupted_leaf_20261108_v1.zip')
with zipfile.ZipFile(target,'x',zipfile.ZIP_DEFLATED) as z:
 for p in selected:z.write(p,p.relative_to(root))
h=hashlib.sha256()
with target.open('rb') as f:
 for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
r=dict(job=job,archive=str(target),bytes=target.stat().st_size,sha256=h.hexdigest(),files=len(selected),old_process_confirmed_missing=True,quantum_final_admission=False,licensed_payload_included=False)
(target.with_suffix('.json')).write_text(json.dumps(r,indent=2));print(json.dumps(r))
