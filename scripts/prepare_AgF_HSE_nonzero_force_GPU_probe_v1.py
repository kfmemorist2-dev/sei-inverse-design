"""Prepare four experimental GPU HSE force comparisons from audited CPU frames."""
from pathlib import Path
import hashlib,json,io,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from normalize_VASP_text_inputs import normalize_vasp_text_inputs
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 source=ROOT/'results/AgF_HSE_closed_raw_audit_v1';a=json.loads((source/'analysis.json').read_bytes())
 if a['nontrivial_GPU_force_parity_verified'] or len(a['nonzero_CPU_reference_frames'])!=4 or a['elastic_properties_admitted'] or a['new_CPU_scientific_calculations']!=0:raise ValueError('Expected unqualified audited references required')
 if sha(source/'executed_analyzer.py')!=a['analyzer_sha256']:raise ValueError('Executed source analyzer changed')
 entry=a['source_archive_receipt'];archive=ROOT/entry['local_file']
 if archive.stat().st_size!=entry['bytes'] or sha(archive)!=entry['sha256']:raise ValueError('Original source archive changed')
 profile_path=ROOT/'deployment/AgF_HSE_GPU_profile_v1/manifest.json';profile=json.loads(profile_path.read_bytes())
 for name,digest in profile['files'].items():
  if sha(profile_path.parent/name)!=digest:raise ValueError('Existing static profiling inputs changed')
 out=ROOT/'deployment/AgF_HSE_nonzero_force_GPU_probe_v1';out.mkdir(exist_ok=False);records=[]
 with zipfile.ZipFile(archive) as z:
  for reference in a['nonzero_CPU_reference_frames']:
   label=reference['label'];stage=reference['source_stage'];leaf=out/label;leaf.mkdir();raw_xml=z.read('campaigns/hybrid_mechanics_v1/AgF/'+stage+'/vasprun.xml')
   if hashlib.sha256(raw_xml).hexdigest()!=reference['XML_sha256']:raise ValueError('Actual native reference changed')
   tree=ET.fromstring(raw_xml);step=tree.findall('calculation')[reference['calculation_index_zero_based']];forces=np.array([[float(v) for v in row.text.split()] for row in step.findall("varray[@name='forces']/v")])
   if not np.allclose(forces,reference['forces_eV_A'],atol=0,rtol=0) or float(step.find("energy/i[@name='e_0_energy']").text)!=reference['energy_eV']:raise ValueError('Actual selected E/F reference differs')
   seed=(source/reference['POSCAR_file']).read_bytes()
   if hashlib.sha256(seed).hexdigest()!=reference['POSCAR_sha256']:raise ValueError('Extracted CPU frame POSCAR changed')
   actual=read(io.BytesIO(raw_xml),format='vasp-xml',index=reference['calculation_index_zero_based']);prepared=read(io.StringIO(seed.decode()),format='vasp');_,distance=find_mic(actual.positions-prepared.positions,actual.cell,pbc=True)
   if max(distance)>1e-7 or not np.allclose(actual.cell.array,prepared.cell.array,atol=1e-8,rtol=0):raise ValueError('GPU seed is not actual CPU native frame')
   (leaf/'POSCAR').write_bytes(seed);(leaf/'reference_CPU_native.xml').write_bytes(raw_xml);(leaf/'reference_CPU_frame.json').write_text(json.dumps(reference,indent=2),encoding='utf-8')
   (leaf/'source_native_INCAR').write_bytes((source/(stage+'_source_INCAR')).read_bytes())
   inc=Incar.from_str((leaf/'source_native_INCAR').read_text());before=dict(inc);inc.update(IBRION=-1,NSW=0,NCORE=1,NPAR=1,KPAR=1,NELECT=18);inc.write_file(leaf/'INCAR');(leaf/'KPOINTS').write_bytes((source/(stage+'_source_KPOINTS')).read_bytes());normalize_vasp_text_inputs(leaf)
   allowed={'IBRION','NSW','NCORE','NPAR','KPAR','NELECT'}
   if any(inc.get(k)!=before.get(k) for k in set(inc)|set(before) if k not in allowed):raise ValueError('Unapproved source scientific setting change')
   records.append(dict(endpoint=label,folder=label,NELECT=18,source_CPU_native_stage=stage,source_CPU_calculation_index=reference['calculation_index_zero_based'],source_CPU_native_XML_sha256=reference['XML_sha256'],source_CPU_reference_frame_sha256=sha(leaf/'reference_CPU_frame.json')))
 alias='queue_AgF_HSE_nonzero_force_GPU_probe_v1.py';worker=ROOT/'deployment/Li2S_size_remaining_v2/queue_Li2S_size_remaining_v2.py';(out/alias).write_bytes(worker.read_bytes())
 config=dict(metadata=dict(case=out.name,phase='AgF',atoms=2,charge_e=0,NELECT=18,expected_paw_valence=dict(Ag=11,F=7),functional='HSE06',ENCUT_eV=1050,kmesh=[6,6,6],source_actual_raw_audit='results/AgF_HSE_closed_raw_audit_v1/analysis.json',source_actual_raw_audit_sha256=sha(source/'analysis.json'),source_native_halfstep_elastic_QA_passed=False,PBE_training_admitted=False,PBE_reaction_energy_admitted=False,scope='Four static CPU/GPU E/F/stress comparisons at actual native displaced geometries; not a native workflow certificate or accepted AgF elasticity'),records=records,calculation_kind='experimental_HSE_static_backend_probe',enable_ACC_profiling=True,ACC_profiling_support=profile['ACC_profiling_support'],PAW_source_kind=profile['PAW_source_kind'],private_PAW_components=profile['private_PAW_components'],required_GPU_binary_sha256='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2',force_acceptance_eV_A=.05,acceptance_thresholds=dict(energy_eV_atom=.0001,force_eV_A=.001,stress_GPa=.01),requires_Fock_specific_GPU_execution_evidence=True,nontrivial_force_validation=False,native_HSE_workflow_certified=False,production_transport_admitted=False,training_admitted=False,source_profile_manifest_sha256=sha(profile_path),source_modified_tags=['IBRION','NSW','NCORE','NPAR','KPAR','NELECT'],files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
 (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8');print(json.dumps(dict(package=out.name,new_GPU_static_calls=4,new_CPU_calculations=0,manifest_sha256=sha(out/'manifest.json'))))
if __name__=='__main__':main()
