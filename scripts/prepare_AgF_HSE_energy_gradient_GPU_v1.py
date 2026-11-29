"""GPU-only energy/force consistency diagnostic after a failed HSE parity case."""
from pathlib import Path
import hashlib,json,io,zipfile
import numpy as np
from ase.io import read,write
from pymatgen.io.vasp import Incar
from normalize_VASP_text_inputs import normalize_vasp_text_inputs
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 audit_path=ROOT/'results/AgF_HSE_nonzero_force_partial_raw_audit_v1.json';a=json.loads(audit_path.read_bytes());comparison=next(r for r in a['checks'] if r['case']=='elastic_frame13')
 if comparison['nonzero_static_numerical_comparison_passed'] or not comparison['Fock_specific_GPU_execution_verified']:raise ValueError('Expected actual GPU force discrepancy required')
 original=ROOT/'deployment/AgF_HSE_nonzero_force_GPU_probe_v1';source=json.loads((original/'manifest.json').read_bytes())
 if sha(original/'manifest.json')!=a['package_manifest_sha256']:raise ValueError('Original source package changed')
 for name,digest in source['files'].items():
  if sha(original/name)!=digest:raise ValueError('Frozen reference source changed')
 entry=a['source_checkpoint'];matches=list((ROOT/'results/dedicated_checkpoints').glob('*/'+entry['local_file']))
 if len(matches)!=1 or sha(matches[0])!=entry['sha256']:raise ValueError('Actual HSE raw checkpoint changed')
 with zipfile.ZipFile(matches[0]) as z:raw_bytes=z.read('queue/'+a['job']+'/elastic_frame13_raw.zip')
 if hashlib.sha256(raw_bytes).hexdigest()!=comparison['raw_archive_sha256']:raise ValueError('Actual HSE force case changed')
 with zipfile.ZipFile(io.BytesIO(raw_bytes)) as z:
  xml=z.read('vasprun.xml');incar=Incar.from_str(z.read('INCAR').decode());mesh=z.read('KPOINTS')
 if hashlib.sha256(xml).hexdigest()!=comparison['XML_sha256']:raise ValueError('Actual base XML differs')
 out=ROOT/'deployment/AgF_HSE_energy_gradient_GPU_v1';out.mkdir(exist_ok=False);(out/'source_actual_GPU.xml').write_bytes(xml);atoms=read(io.BytesIO(xml),format='vasp-xml');records=[]
 if atoms.get_chemical_symbols()!=['Ag','F']:raise ValueError('Explicit source atom order required')
 incar.update(EDIFF=1e-9);direction=np.array([1.,0.,0.])
 for label,offset in [('center',0.),('minus001',-.001),('plus001',.001),('minus002',-.002),('plus002',.002)]:
  leaf=out/label;leaf.mkdir();current=atoms.copy();current.calc=None;current.positions[0]+=offset*direction;write(leaf/'POSCAR',current,format='vasp',direct=True,sort=False);incar.write_file(leaf/'INCAR');(leaf/'KPOINTS').write_bytes(mesh);normalize_vasp_text_inputs(leaf);records.append(dict(endpoint=label,folder=label,NELECT=18,amplitude_A=offset))
 alias='queue_AgF_HSE_energy_gradient_GPU_v1.py';(out/alias).write_bytes((original/'queue_AgF_HSE_nonzero_force_GPU_probe_v1.py').read_bytes())
 config=dict(metadata=dict(case=out.name,phase='AgF',atoms=2,charge_e=0,NELECT=18,expected_paw_valence=dict(Ag=11,F=7),functional='HSE06',ENCUT_eV=1050,kmesh=[6,6,6],source_failed_comparison=audit_path.relative_to(ROOT).as_posix(),source_failed_comparison_sha256=sha(audit_path),source_actual_GPU_XML_sha256=sha(out/'source_actual_GPU.xml'),source_reference_case='elastic_frame13',source_CPU_GPU_force_comparison_passed=False,source_original_EDIFF_eV=1e-7,fresh_EDIFF_eV=1e-9,perturbed_atom_index=0,direction_cartesian=direction.tolist(),finite_difference_amplitudes_A=[-.002,-.001,0,.001,.002],force_gradient_absolute_limit_eV_A=.001,finite_difference_range_difference_limit_eV_A=.001,energy_for_force_comparison='actual VASP e_fr_energy at each fixed geometry; E0 also retained',scope='Five tightly converged GPU static points to diagnose local analytic-force/free-energy consistency; never overrides failed CPU/GPU parity or certifies native HSE/elasticity'),records=records,calculation_kind='experimental_HSE_static_backend_probe',enable_ACC_profiling=True,ACC_profiling_support=source['ACC_profiling_support'],PAW_source_kind=source['PAW_source_kind'],private_PAW_components=source['private_PAW_components'],required_GPU_binary_sha256=source['required_GPU_binary_sha256'],force_acceptance_eV_A=.05,native_HSE_workflow_certified=False,production_transport_admitted=False,training_admitted=False,files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
 (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8');print(json.dumps(dict(package=out.name,calls=5,new_CPU_calculations=0,manifest_sha256=sha(out/'manifest.json'))))
if __name__=='__main__':main()
