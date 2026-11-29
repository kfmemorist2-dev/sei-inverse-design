"""Reaudit actual five-plus-one frozen calls, retaining each original job identity."""
from pathlib import Path
import argparse, hashlib, io, json, tempfile, zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar
from audit_alpha_buckling_ionic_relax_v1 import checkpoint
from frozen_barrier_contract import summarize_pairs
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import require_same_paw, require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result
from vasp_runtime_precision_contract import require_actual_ediff

ROOT=Path(__file__).resolve().parents[1]
BINARY='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2'

def sha(data):return hashlib.sha256(data).hexdigest()

def audit(old_manifest,new_manifest):
    original=ROOT/'deployment/Li2S_size_frozen_checks_v1'
    expected=json.loads((original/'manifest.json').read_bytes())
    source_audit_path=ROOT/expected['metadata']['source_raw_audit']
    source_payload=source_audit_path.read_bytes();source_audit=json.loads(source_payload)
    if sha(source_payload)!=expected['metadata']['source_raw_audit_sha256'] or not source_audit['full_pilot_force_gate_accepted'] or source_audit['forward_barrier_eV']!=expected['metadata']['reference_pilot_barrier_eV'] or source_audit['source_climb_trajectory_sha256']!=expected['metadata']['source_trajectory_sha256']:raise ValueError('Original actual path audit binding differs')
    specs={r['endpoint']:r for r in expected['records']}
    if len(specs)!=6:raise ValueError('Original six-call contract required')
    records={};raw_checks=[];sources=[];geometries={};shared=None
    jobs=[('Li2S_size_frozen_checks_V100_v1_20261107','Li2S_size_frozen_checks_submission_v1.json',old_manifest),
          ('Li2S_size_remaining_V100_v2_20261108','Li2S_size_remaining_submission_v2.json',new_manifest)]
    for job,receipt_name,manifest in jobs:
        receipt=json.loads((ROOT/'results'/receipt_name).read_bytes())
        package_dir=ROOT/receipt['package'];payload=(package_dir/'manifest.json').read_bytes();config=json.loads(payload)
        if sha(payload)!=receipt['package_manifest_sha256']:raise ValueError('Submitted package changed')
        for name,digest in config['files'].items():
            if sha((package_dir/name).read_bytes())!=digest:raise ValueError('Frozen package input changed')
        if config['expected_PAW_sha256']!=expected['expected_PAW_sha256']:raise ValueError('Different PAW bytes')
        for spec in config['records']:
            if spec!=specs.get(spec['endpoint']):raise ValueError('Recovery record differs from original six')
            for name in ['INCAR','POSCAR','KPOINTS']:
                if (package_dir/spec['folder']/name).read_bytes()!=(original/spec['folder']/name).read_bytes():raise ValueError('Recovery numerical or geometry input changed')
        entry,archive=checkpoint(manifest,job);prefix='queue/'+job+'/'
        with zipfile.ZipFile(archive) as outer:
            provenance=json.loads(outer.read(prefix+'provenance.json'))
            state=json.loads(outer.read(prefix+'status.json'));backend=json.loads(outer.read(prefix+'backend_approval.json'))
            if provenance['package']!=config or provenance['PAW_sha256']!=expected['expected_PAW_sha256'] or not backend['accepted'] or backend['binary_sha256']!=BINARY:raise ValueError('Actual provenance/backend differs')
            if sha(outer.read(prefix+'executed_script.py'))!=receipt['worker_sha256']:raise ValueError('Executed worker differs')
            if state['CPU_scientific_fallback'] or state['physical_gpu']!=2 or state['GPU_UUID']!=provenance['GPU_UUID'] or provenance['environment']['CUDA_VISIBLE_DEVICES']!=provenance['GPU_UUID']:raise ValueError('Actual GPU placement differs')
            names=set(outer.namelist());result_name=next((prefix+n for n in ['result.json','partial_result.json'] if prefix+n in names),None)
            rows=json.loads(outer.read(result_name))['results'] if result_name else []
            closed=[]
            for row in rows:
                label=row['endpoint'];spec=specs[label]
                if label in records or row['source_record']!=spec or spec not in config['records']:raise ValueError('Duplicate or foreign quantum call')
                data=outer.read(prefix+label+'_raw.zip')
                with zipfile.ZipFile(io.BytesIO(data)) as raw,tempfile.TemporaryDirectory() as tmp:
                    if any(Path(n).name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'} for n in raw.namelist()):raise ValueError('Unexpected private payload')
                    leaf=Path(tmp)
                    for name in ['INCAR','POSCAR','KPOINTS']:
                        b=raw.read(name)
                        if sha(b)!=expected['files'][spec['folder']+'/'+name]:raise ValueError('Actual input differs from original frozen contract')
                        (leaf/name).write_bytes(b)
                    xml=raw.read('vasprun.xml');(leaf/'vasprun.xml').write_bytes(xml)
                    if sha(xml)!=row['XML_sha256']:raise ValueError('Actual XML hash differs')
                    require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'))
                    require_same_paw(xml,[dict(atomspertype=53,element='Li',valence=3.0,pseudopotential='PAW_PBE Li_sv 10Sep2004'),dict(atomspertype=27,element='S',valence=6.0,pseudopotential='PAW_PBE S 06Sep2000')])
                    tree=ET.fromstring(xml)
                    def param(key):
                        node=tree.find("parameters//i[@name='"+key+"']")
                        if node is None:raise ValueError('Actual XML parameter absent: '+key)
                        return node.text.strip()
                    inc=Incar.from_file(leaf/'INCAR')
                    require_actual_ediff(raw.read('OUTCAR'),1e-8,param('EDIFF'))
                    for key in ['IBRION','NSW','ISPIN','ISYM','NELM','ISMEAR']:
                        if int(param(key))!=int(inc[key]):raise ValueError('Actual runtime settings differ: '+key)
                    if float(param('ENMAX'))!=spec['ENCUT_eV'] or unshifted_gamma_mesh((leaf/'KPOINTS').read_text())!=spec['kmesh'] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=spec['kmesh']:raise ValueError('Actual cutoff/mesh differs')
                    if param('GGA').upper()!='PE' or any(param(k).upper() not in ['F','FALSE','.FALSE.'] for k in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']):raise ValueError('Actual Hamiltonian differs')
                    common={k:v for k,v in inc.items() if k not in ['ENCUT','SYSTEM']}
                    if shared is None:shared=common
                    elif common!=shared:raise ValueError('Other numerical parameters changed')
                    q=charge_and_result(leaf);initial=read(leaf/'POSCAR',format='vasp');final=read(leaf/'vasprun.xml',format='vasp-xml')
                    if q['charge_e']!=-1 or q['NELECT']!=322 or final.get_chemical_symbols()!=['Li']*53+['S']*27:raise ValueError('Actual composition/charge differs')
                    if not np.allclose(initial.cell.array,final.cell.array,atol=1e-8,rtol=0):raise ValueError('Frozen cell moved')
                    _,distance=find_mic(initial.positions-final.positions,initial.cell,pbc=True)
                    if max(distance)>1e-6:raise ValueError('Frozen atoms moved')
                    frozen_displacement=float(max(distance))
                    geometry=spec['geometry']
                    if geometry in geometries:
                        ref=geometries[geometry]
                        _,distance=find_mic(ref.positions-initial.positions,ref.cell,pbc=True)
                        if max(distance)>1e-7 or not np.allclose(ref.cell.array,initial.cell.array,atol=1e-8,rtol=0):raise ValueError('Cross-job frozen geometry mismatch')
                    else:geometries[geometry]=initial
                    force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max())
                    if abs(q['energy_eV']-row['energy_eV'])>1e-8 or abs(force-row['max_force_eV_A'])>1e-8 or not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['stress_VASP_kbar']).all():raise ValueError('Actual derivatives mismatch/nonfinite')
                    steps=tree.findall('calculation')
                    if len(steps)!=1 or not steps[0].findall('scstep'):raise ValueError('Exactly one actual static ionic record required')
                    records[label]=dict(energy_eV=q['energy_eV'])
                    raw_checks.append(dict(endpoint=label,source_job=job,source_checkpoint_sha256=entry['sha256'],raw_archive_sha256=sha(data),XML_sha256=sha(xml),actual_energy_eV=q['energy_eV'],actual_max_force_eV_A=force,actual_NELECT=322,actual_charge_e=-1,actual_runtime_EDIFF_eV=1e-8,actual_ENCUT_eV=spec['ENCUT_eV'],actual_kmesh=spec['kmesh'],frozen_geometry_max_displacement_A=frozen_displacement,SCF_iterations=len(steps[0].findall('scstep')),normal_GPU_termination_verified=True,actual_XML_PAW_signature_verified=True))
                    closed.append(label)
            sources.append(dict(job=job,checkpoint=entry,closed_calls=closed))
    report=summarize_pairs(records,expected['records'],expected['metadata']['frozen_difference_target_eV'],expected['metadata']['reference_pilot_barrier_eV'])
    report.update(case='Li2S_size_mixed_frozen_v2',source_jobs=sources,raw_quantum_checks=raw_checks,original_package_manifest_sha256=sha((original/'manifest.json').read_bytes()),actual_PAW_sha256=expected['expected_PAW_sha256'],analyzer_sha256=sha(Path(__file__).read_bytes()),scope='Explicit mixed-job six-call frozen sensitivity audit; neither finite-size convergence nor stronger-setting reoptimized NEB or conductivity')
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--old-manifest',type=Path,default=ROOT/'results/dedicated_checkpoints/20261108T090855Z/manifest.json');p.add_argument('--new-manifest',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    if a.output.exists():raise ValueError('Do not overwrite an existing audit')
    report=audit(a.old_manifest.resolve(),a.new_manifest.resolve());a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps(dict(output=str(a.output),all_expected_calls_closed=report['all_expected_calls_closed'],missing_closed_calls=report['missing_closed_calls'],frozen_geometry_energy_sensitivity_accepted=report['frozen_geometry_energy_sensitivity_accepted'])))
