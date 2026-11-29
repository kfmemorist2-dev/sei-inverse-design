"""Experimental nonzero HSE static comparisons; never certify native elasticity."""
from pathlib import Path
import argparse,hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from audit_alpha_buckling_ionic_relax_v1 import checkpoint
from audit_LiF_symmetry_generator_outputs import gpu_activity
from neb_raw_identity_contract import paw_signature,require_normal_gpu_termination
from recorded_input_encoding_contract import require_recorded_LF_input
from queue_dedicated_DFT_parity import charge_and_result
from gamma_mesh_contract import unshifted_gamma_mesh
from vasp_runtime_precision_contract import require_actual_ediff

ROOT=Path(__file__).resolve().parents[1]
CASE='AgF_HSE_nonzero_force_GPU_probe_v1'
JOB='AgF_HSE_nonzero_force_P40_v1_20261108'
def sha(b):return hashlib.sha256(b).hexdigest()

def source_preflight():
    package=ROOT/'deployment'/CASE;data=(package/'manifest.json').read_bytes();config=json.loads(data)
    submitted=json.loads((ROOT/'results/AgF_HSE_nonzero_force_GPU_submission_v1.json').read_bytes())
    if sha(data)!=submitted['package_manifest_sha256']:raise ValueError('Submitted HSE package changed')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen HSE member changed')
    source_path=ROOT/config['metadata']['source_actual_raw_audit'];source=json.loads(source_path.read_bytes())
    if sha(source_path.read_bytes())!=config['metadata']['source_actual_raw_audit_sha256'] or source['elastic_properties_admitted'] or source['nontrivial_GPU_force_parity_verified']:
        raise ValueError('Actual unqualified source reference lineage differs')
    references={}
    for spec in config['records']:
        leaf=package/spec['folder'];reference=json.loads((leaf/'reference_CPU_frame.json').read_bytes())
        xml=(leaf/'reference_CPU_native.xml').read_bytes();tree=ET.fromstring(xml)
        if sha(xml)!=spec['source_CPU_native_XML_sha256'] or sha((leaf/'reference_CPU_frame.json').read_bytes())!=spec['source_CPU_reference_frame_sha256'] or reference not in source['nonzero_CPU_reference_frames']:
            raise ValueError('Selected actual CPU reference changed')
        index=spec['source_CPU_calculation_index'];step=tree.findall('calculation')[index]
        forces=np.array([[float(v) for v in row.text.split()] for row in step.findall("varray[@name='forces']/v")])
        if float(step.find("energy/i[@name='e_0_energy']").text)!=reference['energy_eV'] or not np.allclose(forces,reference['forces_eV_A'],atol=0,rtol=0) or float(np.linalg.norm(forces,axis=1).max())<=.005:
            raise ValueError('Actual CPU force is missing, changed or trivial')
        cpu=read(io.BytesIO(xml),format='vasp-xml',index=index);seed=read(leaf/'POSCAR',format='vasp')
        _,distance=find_mic(seed.positions-cpu.positions,cpu.cell,pbc=True)
        if seed.get_chemical_symbols()!=cpu.get_chemical_symbols() or max(distance)>1e-7 or not np.allclose(seed.cell.array,cpu.cell.array,atol=1e-8,rtol=0):raise ValueError('HSE static seed/reference geometry mismatch')
        native=Incar.from_file(leaf/'source_native_INCAR');static=Incar.from_file(leaf/'INCAR')
        for key in set(native)|set(static):
            if key not in config['source_modified_tags'] and native.get(key)!=static.get(key):raise ValueError('HSE input changed beyond recorded static/parallel tags')
        references[spec['endpoint']]=(reference,cpu,paw_signature(xml))
    if len(references)!=4:raise ValueError('Exactly four distinct actual reference frames required')
    return package,config,submitted,references

def audit(manifest=None):
    package,config,submitted,references=source_preflight();checks=[];source_entry=None
    if manifest is not None:
        source_entry,archive=checkpoint(manifest,JOB);prefix='queue/'+JOB+'/'
        with zipfile.ZipFile(archive) as outer:
            provenance=json.loads(outer.read(prefix+'provenance.json'));backend=json.loads(outer.read(prefix+'backend_approval.json'));state=json.loads(outer.read(prefix+'status.json'))
            if provenance['package']!=config or not backend['accepted'] or backend['binary_sha256']!=config['required_GPU_binary_sha256'] or sha(outer.read(prefix+'executed_script.py'))!=submitted['worker_sha256']:
                raise ValueError('Actual HSE GPU package/backend/worker differs')
            if state['CPU_scientific_fallback'] or state['physical_gpu']!=1 or provenance['environment']['CUDA_VISIBLE_DEVICES']!=provenance['GPU_UUID']:raise ValueError('Actual GPU execution placement differs')
            names=set(outer.namelist());result=next((prefix+n for n in ['result.json','partial_result.json'] if prefix+n in names),None)
            rows=json.loads(outer.read(result))['results'] if result else []
            for saved in rows:
                label=saved['endpoint'];spec=next(s for s in config['records'] if s['endpoint']==label)
                if saved['source_record']!=spec or any(c['case']==label for c in checks):raise ValueError('Duplicate or foreign HSE comparison')
                reference,cpu,signature=references[label];payload=outer.read(prefix+label+'_raw.zip')
                with zipfile.ZipFile(io.BytesIO(payload)) as raw,tempfile.TemporaryDirectory() as tmp:
                    leaf=Path(tmp);encoding=json.loads(raw.read('input_text_encoding.json'))
                    for name in ['INCAR','POSCAR','KPOINTS']:
                        b=raw.read(name);require_recorded_LF_input(name,(package/spec['folder']/name).read_bytes(),b,config['files'][spec['folder']+'/'+name],encoding);(leaf/name).write_bytes(b)
                    xml=raw.read('vasprun.xml');(leaf/'vasprun.xml').write_bytes(xml);tree=ET.fromstring(xml)
                    if sha(xml)!=saved['XML_sha256'] or paw_signature(xml)!=signature:raise ValueError('Actual HSE XML/PAW differs')
                    require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'));q=charge_and_result(leaf)
                    def parameter(k):
                        node=tree.find("parameters//i[@name='"+k+"']")
                        if node is None:raise ValueError('Actual HSE parameter missing: '+k)
                        return node.text.strip()
                    if parameter('LHFCALC').upper() not in ['T','TRUE','.TRUE.'] or parameter('GGA').upper()!='PE' or int(parameter('ISPIN'))!=1 or int(parameter('IBRION'))!=-1 or int(parameter('NSW'))!=0 or float(parameter('ENMAX'))!=1050 or float(parameter('AEXX'))!=.25 or float(parameter('HFSCREEN'))!=.2:
                        raise ValueError('Actual HSE functional or static branch differs')
                    if any(parameter(k).upper() not in ['F','FALSE','.FALSE.'] for k in ['LDAU','LSORBIT','LNONCOLLINEAR']):raise ValueError('Actual HSE extra Hamiltonian differs')
                    require_actual_ediff(raw.read('OUTCAR'),1e-7,parameter('EDIFF'))
                    if unshifted_gamma_mesh((leaf/'KPOINTS').read_text())!=[6,6,6] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=[6,6,6] or q['NELECT']!=18 or q['charge_e']!=0:raise ValueError('Actual HSE precision/charge differs')
                    actual=read(leaf/'vasprun.xml',format='vasp-xml');_,distance=find_mic(actual.positions-cpu.positions,cpu.cell,pbc=True)
                    if actual.get_chemical_symbols()!=cpu.get_chemical_symbols() or max(distance)>1e-6 or not np.allclose(actual.cell.array,cpu.cell.array,atol=1e-7,rtol=0):raise ValueError('HSE frozen geometry moved')
                    if len(tree.findall('calculation'))!=1 or abs(q['energy_eV']-saved['energy_eV'])>1e-8 or not np.allclose(q['forces_eV_A'],saved['forces_eV_A'],atol=1e-8,rtol=0):raise ValueError('Actual HSE raw derivatives/report differ')
                    de=abs(q['energy_eV']-reference['energy_eV'])/2;df=float(abs(q['forces_eV_A']-np.asarray(reference['forces_eV_A'])).max());ds=float(abs(q['stress_VASP_kbar']*.1-np.asarray(reference['stress_VASP_compressive_GPa'])).max())
                    if not np.isfinite([de,df,ds]).all():raise ValueError('Nonfinite HSE comparison')
                    activity=gpu_activity(json.loads(outer.read(prefix+label+'_GPU_use.json')),provenance['GPU_UUID']);text=raw.read('vasp.stdout').decode(errors='replace');kernels=[]
                    for block in re.split(r'(?m)^(?=/[^\n]+\.f90\s*$)',text):
                        header=block.splitlines()[0] if block.splitlines() else ''
                        if re.search(r'/fock[^/]*\.f90\s*$',header,re.I):
                            n=sum(int(v.replace(',','')) for v in re.findall(r'kernel launched ([\d,]+) times',block))
                            if n>0:kernels.append(dict(source_filename=header.rsplit('/',1)[-1],kernel_launches=n))
                    limits=config['acceptance_thresholds'];numeric=de<=limits['energy_eV_atom'] and df<=limits['force_eV_A'] and ds<=limits['stress_GPa']
                    checks.append(dict(case=label,source_CPU_calculation_index=spec['source_CPU_calculation_index'],source_CPU_force_eV_A=reference['max_force_eV_A'],energy_difference_eV_atom=de,max_force_component_difference_eV_A=df,max_stress_component_difference_GPa=ds,nonzero_static_numerical_comparison_passed=bool(numeric),actual_GPU_activity=activity,Fock_profiled_GPU_kernels=kernels,Fock_specific_GPU_execution_verified=bool(kernels),XML_sha256=sha(xml),raw_archive_sha256=sha(payload)))
    complete=len(checks)==4
    return dict(job=JOB,source_only=manifest is None,source_checkpoint=source_entry,all_four_actual_CPU_frames_verified=True,package_manifest_sha256=sha((package/'manifest.json').read_bytes()),actual_GPU_cases_verified=len(checks),all_four_GPU_cases_closed=complete,checks=checks,all_four_nonzero_static_comparisons_passed=bool(complete and all(c['nonzero_static_numerical_comparison_passed'] and c['Fock_specific_GPU_execution_verified'] for c in checks)),native_HSE_GPU_workflow_certified=False,HSE_elastic_properties_admitted=False,full_HSE_backend_certified=False,PBE_training_admitted=False,analyzer_sha256=sha(Path(__file__).read_bytes()))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--manifest',type=Path);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    if a.output.exists():raise ValueError('Do not overwrite earlier audit')
    result=audit(a.manifest);a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8');a.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes());print(json.dumps(dict(output=str(a.output),source_only=result['source_only'],actual_GPU_cases_verified=result['actual_GPU_cases_verified'],all_four_passed=result['all_four_nonzero_static_comparisons_passed'],native_HSE_certified=False)))
