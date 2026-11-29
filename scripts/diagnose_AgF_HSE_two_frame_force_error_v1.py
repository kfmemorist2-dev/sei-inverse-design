"""Signed force-error diagnostic from two actual audited HSE displacement calls."""
from pathlib import Path
import io,json,zipfile,hashlib
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from audit_AgF_HSE_nonzero_force_GPU_v1 import audit,source_preflight,JOB
from audit_alpha_buckling_ionic_relax_v1 import checkpoint
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 manifest=ROOT/'results/dedicated_checkpoints/20261108T174944Z/manifest.json'
 verified=audit(manifest);saved=ROOT/'results/AgF_HSE_nonzero_force_partial_raw_audit_v2.json'
 if verified!=json.loads(saved.read_bytes()):raise ValueError('Actual CPU/GPU raw comparison cannot be reconstructed')
 package,config,submitted,refs=source_preflight();entry,archive=checkpoint(manifest,JOB)
 labels=['elastic_frame13','elastic_frame14'];positions={};forces={};cpu={};signs={}
 parent=read(package/'elastic_frame13/reference_CPU_native.xml',format='vasp-xml',index=0)
 with zipfile.ZipFile(archive) as z:
  prefix='queue/'+JOB+'/';name=prefix+('result.json' if prefix+'result.json' in z.namelist() else 'partial_result.json')
  rows={r['endpoint']:r for r in json.loads(z.read(name))['results']}
  for label in labels:
   ref,atoms,signature=refs[label];delta,_=find_mic(atoms.positions-parent.positions,parent.cell,pbc=True)
   indices=np.argwhere(abs(delta)>1e-7)
   if len(indices)!=1 or indices[0].tolist()!=[0,0] or abs(abs(delta[0,0])-.015)>1e-7:raise ValueError('Expected actual Ag0x signed .015A displacement absent')
   signs[label]=float(delta[0,0]);forces[label]=np.asarray(rows[label]['forces_eV_A']);cpu[label]=np.asarray(ref['forces_eV_A'])
 plus=next(k for k in labels if signs[k]>0);minus=next(k for k in labels if signs[k]<0);h=(signs[plus]-signs[minus])/2
 if abs(signs[plus]+signs[minus])>1e-7:raise ValueError('Displacements not opposite')
 errors={k:forces[k]-cpu[k] for k in labels};even=(errors[plus]+errors[minus])/2;odd=(errors[plus]-errors[minus])/2
 cpu_response=-(cpu[plus]-cpu[minus])/(2*h);gpu_response=-(forces[plus]-forces[minus])/(2*h)
 result=dict(source_actual_raw_audit=saved.relative_to(ROOT).as_posix(),source_raw_audit_sha256=sha(saved.read_bytes()),source_checkpoint_sha256=entry['sha256'],actual_signed_displacements_A=signs,displaced_atom=0,displaced_axis=0,CPU_force_eV_A={k:v.tolist() for k,v in cpu.items()},GPU_force_eV_A={k:v.tolist() for k,v in forces.items()},force_error_even_component_eV_A=even.tolist(),force_error_odd_component_eV_A=odd.tolist(),maximum_even_error_eV_A=float(abs(even).max()),maximum_odd_error_eV_A=float(abs(odd).max()),CPU_negative_force_derivative_column_eV_A2=cpu_response.tolist(),GPU_negative_force_derivative_column_eV_A2=gpu_response.tolist(),maximum_response_column_difference_eV_A2=float(abs(gpu_response-cpu_response).max()),force_difference_gate_overridden=False,native_HSE_GPU_workflow_certified=False,elastic_Cij_or_moduli_assigned=False,root_cause_identified=False,scope='Finite-displacement response at one amplitude; not converged Hessian, elastic tensor or explanation of backend force discrepancy',analyzer_sha256=sha(Path(__file__).read_bytes()))
 out=ROOT/'results/AgF_HSE_two_frame_force_error_diagnostic_v1.json'
 if out.exists():raise FileExistsError('Preserve prior diagnostics')
 out.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8');print(json.dumps({k:result[k] for k in ['maximum_even_error_eV_A','maximum_odd_error_eV_A','maximum_response_column_difference_eV_A2','root_cause_identified']}))
if __name__=='__main__':main()
