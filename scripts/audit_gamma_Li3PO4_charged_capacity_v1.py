"""Audit the gamma phosphate vacancy static capacity run and its frozen source."""
import argparse
import io
import json
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
from ase.io import read

from audit_alpha_buckling_ionic_relax_v1 import checkpoint
from audit_LiF_symmetry_generator_outputs import gpu_activity
from audit_LiF_tight_seeded_NEB_v1 import geometry_equal
from collect_carbonate_NEB_terminal_v1 import ROOT, sha
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from queue_dedicated_DFT_parity import charge_and_result
from recorded_input_encoding_contract import require_recorded_LF_input
from vasp_runtime_precision_contract import require_actual_ediff

CASE = 'gamma_Li3PO4_charged_capacity_GPU_v1'
JOB = 'gamma_Li3PO4_charged_capacity_V100_v1_20261109'


def source_preflight():
    package = ROOT/'deployment'/CASE
    receipt = json.loads((ROOT/'results/gamma_Li3PO4_charged_capacity_submission_v1.json').read_bytes())
    payload = (package/'manifest.json').read_bytes()
    config = json.loads(payload)
    if sha(payload)!=receipt['package_manifest_sha256'] or receipt['job']!=JOB or receipt['kernel_memory_max']!=str(10*1024**3):
        raise ValueError('Submitted capacity contract differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:
            raise ValueError('Frozen capacity input differs: '+name)
    original = ROOT/'deployment/polymorph_vacancy_endpoints_v1'
    manifest = (original/'manifest.json').read_bytes()
    meta = config['metadata']
    if sha(manifest)!=meta['original_polymorph_manifest_sha256']:
        raise ValueError('Original vacancy request differs')
    record = next(r for r in json.loads(manifest)['cases'] if r['case']==meta['source_case'])
    if sha((package/'initial_static/POSCAR').read_bytes())!=record['files']['initial/POSCAR'] or sha((package/'perfect_reference_POSCAR').read_bytes())!=record['files']['perfect_reference_POSCAR']:
        raise ValueError('Actual frozen vacancy geometry differs')
    parent = json.loads((ROOT/'deployment/gamma_normal_force_refinement_GPU_v1/manifest.json').read_bytes())
    if parent['baseline_CONTCAR_sha256']!=meta['source_neutral_parent_CONTCAR_sha256']:
        raise ValueError('Vacancy parent differs')
    expected = [dict(atomspertype=n, element=e, valence=v, pseudopotential=p['titel'])
                for n,e,v,p in zip([47,16,64],['Li','P','O'],[3.,5.,6.],parent['expected_PAW_metadata'],strict=True)]
    return package,config,receipt,expected


def audit(manifest=None):
    package,config,receipt,signature = source_preflight()
    report = dict(case=CASE,source_only=manifest is None,source_geometry_verified=True,
                  actual_static_capacity_verified=False,endpoint_relaxed=False,
                  barrier_eV=None,ionic_conductivity_S_cm=None)
    if manifest is None:
        return report
    entry, archive = checkpoint(manifest,JOB)
    prefix = 'queue/'+JOB+'/'
    with zipfile.ZipFile(archive) as z, tempfile.TemporaryDirectory() as temporary:
        state = json.loads(z.read(prefix+'status.json'))
        backend = json.loads(z.read(prefix+'backend_approval.json'))
        provenance = json.loads(z.read(prefix+'provenance.json'))
        if state['pid']!=int(receipt['unit_properties']['MainPID']) or state['physical_gpu']!=2 or state['CPU_scientific_fallback']:
            raise ValueError('Actual controller/placement differs')
        if provenance['package']!=config or provenance['PAW_sha256']!=config['expected_PAW_sha256'] or not backend['accepted'] or backend['binary_sha256']!=config['required_GPU_binary_sha256']:
            raise ValueError('Actual binary or PAW binding differs')
        if sha(z.read(prefix+'executed_script.py'))!=receipt['worker_sha256'] or b'GPU_KERNEL_EXECUTED' not in z.read(prefix+'GPU_kernel_proof.txt'):
            raise ValueError('Executed worker or GPU proof differs')
        if provenance['GPU_UUID']!=state['GPU_UUID'] or provenance['environment']['CUDA_VISIBLE_DEVICES']!=state['GPU_UUID']:
            raise ValueError('Actual GPU UUID differs')
        rows = json.loads(z.read(prefix+'result.json'))['results']
        if len(rows)!=1 or rows[0]['source_record']!=config['records'][0]:
            raise ValueError('One exact actual closed capacity call required')
        row = rows[0]
        payload = z.read(prefix+'initial_static_raw.zip')
        activity = gpu_activity(json.loads(z.read(prefix+'initial_static_GPU_use.json')),state['GPU_UUID'])
        with zipfile.ZipFile(io.BytesIO(payload)) as raw:
            if set(raw.namelist())-{'INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout','input_text_encoding.json'}:
                raise ValueError('Unexpected raw member')
            encoding = json.loads(raw.read('input_text_encoding.json'))
            for name in ('INCAR','KPOINTS','POSCAR'):
                relative='initial_static/'+name
                require_recorded_LF_input(name,(package/relative).read_bytes(),raw.read(name),config['files'][relative],encoding)
            xml = raw.read('vasprun.xml')
            outcar = raw.read('OUTCAR')
            require_same_paw(xml,signature)
            require_normal_gpu_termination(outcar,raw.read('vasp.stdout'))
            tree = ET.fromstring(xml)
            runtime = {n.attrib['name']:n.text.strip() for n in tree.findall('parameters//i') if n.text}
            require_actual_ediff(outcar,1e-8,runtime['EDIFF'])
            steps=tree.findall('calculation')
            if len(steps)!=1 or not 0<len(steps[0].findall('scstep'))<220:
                raise ValueError('Actual static SCF gate failed')
            expected = dict(IBRION=-1,NSW=0,ISIF=2,ISPIN=1,ISYM=0,NELM=220,ISMEAR=0)
            if any(int(runtime[k])!=v for k,v in expected.items()) or float(runtime['ENMAX'])!=1050 or runtime['GGA'].upper()!='PE' or float(runtime['SIGMA'])!=.05:
                raise ValueError('Actual static runtime differs')
            if any(runtime[k].upper() not in {'F','FALSE','.FALSE.'} for k in ('LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR')):
                raise ValueError('Actual Hamiltonian differs')
            mesh = list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))
            if mesh!=[4,4,4] or unshifted_gamma_mesh(raw.read('KPOINTS').decode())!=mesh:
                raise ValueError('Actual grid differs')
            leaf = Path(temporary)
            (leaf/'vasprun.xml').write_bytes(xml)
            q = charge_and_result(leaf)
            atoms = read(leaf/'vasprun.xml',format='vasp-xml')
            geometry_equal(atoms,read(package/'initial_static/POSCAR',format='vasp'))
            cont = raw.read('CONTCAR')
            geometry_equal(atoms,read(io.StringIO(cont.decode()),format='vasp'))
            if len(atoms)!=127 or q['charge_e']!=-1 or q['NELECT']!=606 or not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['stress_VASP_kbar']).all():
                raise ValueError('Actual static model or derivatives differ')
            if row['XML_sha256']!=sha(xml) or row['CONTCAR_sha256']!=sha(cont) or abs(row['energy_eV']-q['energy_eV'])>1e-8 or not np.allclose(row['forces_eV_A'],q['forces_eV_A'],atol=1e-8,rtol=0):
                raise ValueError('Raw result differs from worker report')
    report.update(actual_static_capacity_verified=True,source_checkpoint=entry,actual_GPU_activity=activity,
                  SCF_iterations=len(steps[0].findall('scstep')),XML_sha256=sha(xml),raw_archive_sha256=sha(payload),
                  actual_charge_e=q['charge_e'],actual_NELECT=q['NELECT'],static_energy_eV=q['energy_eV'])
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--manifest',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    report=audit(args.manifest)
    with args.output.open('x',encoding='utf-8') as handle:
        json.dump(report,handle,indent=2,allow_nan=False)
    print(json.dumps(report))
