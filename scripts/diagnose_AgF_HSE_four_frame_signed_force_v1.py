"""Compare signed HSE force errors at both actual displacement amplitudes."""
from pathlib import Path
import json,zipfile,hashlib
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from audit_AgF_HSE_nonzero_force_GPU_v1 import audit,source_preflight,JOB
from audit_alpha_buckling_ionic_relax_v1 import checkpoint
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 manifest=ROOT/'results/dedicated_checkpoints/20261108T232250Z/manifest.json';verified=audit(manifest);saved=ROOT/'results/AgF_HSE_nonzero_force_complete_raw_audit_v1.json'
 if verified!=json.loads(saved.read_bytes()) or verified['actual_GPU_cases_verified']!=4:raise ValueError('Actual complete audit differs')
 package,cfg,submitted,refs=source_preflight();entry,archive=checkpoint(manifest,JOB);pairs=[]
 with zipfile.ZipFile(archive) as z:
  rows={r['endpoint']:r for r in json.loads(z.read('queue/'+JOB+'/result.json'))['results']}
  for stage,h in [('elastic',.015),('elastic_halfstep',.0075)]:
   labels=[stage+'_frame13',stage+'_frame14'];signs={};gpu={};cpu={};parents=[]
   for label in labels:
    ref,atoms,_=refs[label];parent=read(package/(label+'/reference_CPU_native.xml'),format='vasp-xml',index=0);parents.append(parent)
    delta,_=find_mic(atoms.positions-parent.positions,parent.cell,pbc=True);indices=np.argwhere(abs(delta)>1e-7)
    if indices.tolist()!=[[0,0]] or abs(abs(delta[0,0])-h)>1e-7:raise ValueError('Actual displacement differs')
    signs[label]=float(delta[0,0]);gpu[label]=np.asarray(rows[label]['forces_eV_A']);cpu[label]=np.asarray(ref['forces_eV_A'])
   plus=next(k for k in labels if signs[k]>0);minus=next(k for k in labels if signs[k]<0)
   if abs(signs[plus]+signs[minus])>1e-7:raise ValueError('Not opposite')
   errors={k:gpu[k]-cpu[k] for k in labels};even=(errors[plus]+errors[minus])/2;odd=(errors[plus]-errors[minus])/2;cr=-(cpu[plus]-cpu[minus])/(2*h);gr=-(gpu[plus]-gpu[minus])/(2*h)
   pairs.append(dict(stage=stage,step_A=h,signed_displacements_A=signs,CPU_negative_force_derivative_column_eV_A2=cr.tolist(),GPU_negative_force_derivative_column_eV_A2=gr.tolist(),error_even_eV_A=even.tolist(),error_odd_eV_A=odd.tolist(),maximum_even_error_eV_A=float(abs(even).max()),maximum_odd_error_eV_A=float(abs(odd).max()),maximum_response_difference_eV_A2=float(abs(gr-cr).max())))
 result=dict(source_raw_audit_sha256=sha(saved.read_bytes()),source_checkpoint_sha256=entry['sha256'],pairs=pairs,root_cause_identified=False,force_gate_overridden=False,HSE_native_or_elastic_certified=False,scope='Two actual signed displacement pairs. Response columns are diagnostic, not converged Hessian or Cij. Different amplitudes can include nonlinear response.',analyzer_sha256=sha(Path(__file__).read_bytes()))
 out=ROOT/'results/AgF_HSE_four_frame_signed_force_diagnostic_v1.json'
 if out.exists():raise FileExistsError('Preserve prior diagnostic')
 out.write_text(json.dumps(result,indent=2,allow_nan=False));print(json.dumps([{k:p[k] for k in ['stage','step_A','maximum_even_error_eV_A','maximum_odd_error_eV_A','maximum_response_difference_eV_A2']} for p in pairs]))
if __name__=='__main__':main()
