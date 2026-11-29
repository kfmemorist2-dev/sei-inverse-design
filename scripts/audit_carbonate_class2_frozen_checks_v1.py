"""Reconstruct carbonate frozen-control precision from actual VASP outputs."""
import argparse
import io
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
from ase.io import read

from audit_LiF_tight_seeded_NEB_v1 import geometry_equal
from audit_carbonate_NEB_terminal_v1 import audit as audit_path
from collect_carbonate_NEB_terminal_v1 import ROOT, sha
from frozen_barrier_contract import summarize_pairs
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import paw_signature, require_normal_gpu_termination, require_same_paw
from queue_dedicated_DFT_parity import charge_and_result
from recorded_input_encoding_contract import require_recorded_LF_input
from vasp_runtime_precision_contract import require_actual_ediff

CASE = 'carbonate_class2_frozen_checks_GPU_v1'
REMOTE = '<HPC_ROOT>/sei_inverse_design/bundles/'+CASE


def source_preflight(index=2):
    case=f'carbonate_class{index}_frozen_checks_GPU_v1'
    job,archivejob={0:(194928,195761),1:(194941,195762),2:(194979,195763)}[index]
    package = ROOT/'deployment'/case
    manifest = (package/'manifest.json').read_bytes()
    submission='carbonate_class2_frozen_checks_submission_v1.json' if index==2 else f'{case}_submission.json'
    source = json.loads((ROOT/'results'/submission).read_bytes())
    config = json.loads(manifest)
    if sha(manifest)!=source['package_manifest_sha256']:
        raise ValueError('Submitted controls package differs')
    for name, digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:
            raise ValueError('Frozen member differs: '+name)
    evidence = ROOT/f'results/carbonate_NEB_terminal_raw_evidence/job{job}_archive{archivejob}/collection_receipt.json'
    path = audit_path(job,evidence)
    retained = (ROOT/'results'/('carbonate_class2_NEB_actual_raw_audit_v1.json' if index==2 else f'carbonate_class{index}_closed_raw_audit_20261114.json')).read_bytes()
    trajectory = (package/'source_climb.traj').read_bytes()
    saved_path=json.loads(retained)
    if ({k:v for k,v in path.items() if k!='analyzer_sha256'}!={k:v for k,v in saved_path.items() if k!='analyzer_sha256'}
        or sha(retained)!=config['source_audit_sha256']
        or sha(trajectory)!=path['climb_trajectory_sha256'] or path['source_archive_sha256']!=config['source_archive_sha256']):
        raise ValueError('Actual accepted source path differs')
    images = read(io.BytesIO(trajectory),format='traj',index='-7:')
    roles = {'initial':0,'saddle':path['sampled_profile']['highest_sampled_image_indices'][0]}
    for spec in config['records']:
        if roles[spec['geometry']]!=spec['image_index']:
            raise ValueError('Wrong frozen geometry role')
        geometry_equal(read(package/spec['folder']/'POSCAR',format='vasp'),images[spec['image_index']])
    return package,config,source


def audit_archive(archive_path, receipt, package, config, source):
    case=config['case']
    job = source['job']
    prefix = f'campaigns/{case}/job_{job}/'
    frozen = f'deployment/{case}/'
    if (receipt['source_job']!=job or receipt['metadata_job']!=source['archive_job']
        or receipt['scientific_admission'] is not False or archive_path.stat().st_size!=receipt['bytes']
        or sha(archive_path.read_bytes())!=receipt['sha256']):
        raise ValueError('Actual archive transfer/identity differs')
    with zipfile.ZipFile(archive_path) as z, tempfile.TemporaryDirectory() as scratch:
        names = z.namelist()
        if len(set(names))!=len(names) or len(names)!=receipt['files']+2:
            raise ValueError('Duplicate or incomplete archive directory')
        for name in names:
            p = PurePosixPath(name)
            if (p.is_absolute() or '..' in p.parts or '\\' in name or ':' in name
                or p.name in {'POTCAR','WAVECAR','CHGCAR','CHG','WAVEDER'}):
                raise ValueError('Unsafe archive member')
            if name not in {'source_scontrol.txt','executed_archiver.py'} and not name.startswith((prefix,frozen)):
                raise ValueError('Unexpected archive scope')
        fields = dict(re.findall(r'(?:^|\s)(\w+)=([^\s]+)',z.read('source_scontrol.txt').decode()))
        if fields.get('JobId')!=str(job) or fields.get('JobState')!='COMPLETED' or fields.get('ExitCode')!='0:0':
            raise ValueError('Successful scientific closure required')
        if sha(z.read('executed_archiver.py'))!=source['archiver_sha256'] or sha(z.read(prefix+'executed_driver.py'))!=source['driver_sha256']:
            raise ValueError('Executed code identity differs')
        if sha(z.read(frozen+'manifest.json'))!=source['package_manifest_sha256']:
            raise ValueError('Archived package manifest differs')
        for name,digest in config['files'].items():
            if sha(z.read(frozen+name))!=digest:
                raise ValueError('Archived frozen member differs: '+name)
        state = json.loads(z.read(prefix+'status.json'))
        provenance = json.loads(z.read(prefix+'provenance.json'))
        if state['stage']!='closed_requires_independent_raw_audit' or state['Slurm_job']!=str(job) or state['CPU_fallback_allowed'] or state['package_manifest_sha256']!=source['package_manifest_sha256']:
            raise ValueError('Actual worker state differs')
        signature = paw_signature((package/'source_initial_vasprun.xml').read_bytes())
        if provenance['PAW_sha256']!=config['expected_PAW_sha256'] or provenance['actual_PAW_signature']!=signature or provenance['binary_sha256']!=config['required_GPU_binary_sha256']:
            raise ValueError('Actual GPU/PAW provenance differs')
        saved = json.loads(z.read(prefix+'result.json'))
        rows = {}
        for spec in config['records']:
            label = spec['folder']
            work = prefix+label+'/'
            encoding = json.loads(z.read(work+'input_text_encoding.json'))
            for filename in ('INCAR','KPOINTS','POSCAR'):
                relative = label+'/'+filename
                require_recorded_LF_input(filename,(package/relative).read_bytes(),z.read(work+filename),config['files'][relative],encoding)
            backend = json.loads(z.read(work+'GPU_backend.json'))
            if backend['Slurm_job_id']!=str(job) or backend['binary_sha256']!=config['required_GPU_binary_sha256'] or backend['CPU_fallback_allowed'] or not backend['CUDA_VISIBLE_DEVICES']:
                raise ValueError('Actual GPU call differs')
            xml = z.read(work+'vasprun.xml')
            outcar = z.read(work+'OUTCAR')
            require_same_paw(xml,signature)
            require_normal_gpu_termination(outcar,z.read(work+'vasp.stdout'))
            tree = ET.fromstring(xml)
            runtime = {n.attrib['name']:n.text.strip() for n in tree.findall('parameters//i') if n.text}
            require_actual_ediff(outcar,config['EDIFF_eV'],runtime['EDIFF'])
            expected = dict(IBRION=-1,NSW=0,ISIF=2,ISPIN=1,ISYM=0,NELM=180,ISMEAR=0)
            if any(int(runtime[k])!=v for k,v in expected.items()) or float(runtime['ENMAX'])!=spec['ENCUT_eV'] or runtime['GGA'].upper()!='PE' or float(runtime['SIGMA'])!=.05:
                raise ValueError('Actual runtime precision/branch differs')
            if any(runtime[k].upper() not in {'F','FALSE','.FALSE.'} for k in ('LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR')):
                raise ValueError('Actual Hamiltonian differs')
            mesh = list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))
            if mesh!=spec['kmesh'] or unshifted_gamma_mesh(z.read(work+'KPOINTS').decode())!=mesh:
                raise ValueError('Actual k mesh differs')
            steps = tree.findall('calculation')
            if len(steps)!=1 or not 0<len(steps[0].findall('scstep'))<180:
                raise ValueError('Unclosed SCF or moving geometry')
            leaf = Path(scratch)
            (leaf/'vasprun.xml').write_bytes(xml)
            q = charge_and_result(leaf)
            atoms = read(leaf/'vasprun.xml',format='vasp-xml')
            geometry_equal(atoms,read(package/label/'POSCAR',format='vasp'))
            geometry_equal(atoms,read(io.StringIO(z.read(work+'CONTCAR').decode()),format='vasp'))
            if len(atoms)!=config['atoms'] or q['NELECT']!=config['NELECT'] or q['charge_e']!=config['charge_e'] or not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['stress_VASP_kbar']).all():
                raise ValueError('Actual composition or derivatives differ')
            rows[label] = dict(spec=spec,energy_eV=q['energy_eV'],XML_sha256=sha(xml),actual_NELECT=q['NELECT'],actual_charge_e=q['charge_e'])
        expected = [dict(spec,endpoint=spec['folder']) for spec in config['records']]
        summary = summarize_pairs(rows,expected,config['frozen_difference_target_eV'],config['reference_pilot_barrier_eV'])
        if rows!=saved['calls'] or summary!=saved['summary']:
            raise ValueError('Independent raw reconstruction differs from worker report')
    return dict(case=case,source_job=job,source_checkpoint=receipt,raw_calls=rows,
                source_archive_sha256=config['source_archive_sha256'],source_trajectory_sha256=config['source_trajectory_sha256'],
                source_package_manifest_sha256=source['package_manifest_sha256'],analyzer_sha256=sha(Path(__file__).read_bytes()),**summary)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source-only',action='store_true')
    parser.add_argument('--class-index',type=int,choices=(0,1,2),default=2)
    args = parser.parse_args()
    package,config,source = source_preflight(args.class_index)
    remote='<HPC_ROOT>/sei_inverse_design/bundles/'+config['case']
    if args.source_only:
        print('Six frozen controls bound to the independently reaudited source path')
        return
    metadata = source['archive_job']
    accounting = subprocess.check_output(['ssh','-o','BatchMode=yes','battery-server',
        f'sacct -j {metadata} -X -n -P -o JobIDRaw,State,ExitCode'],text=True)
    if [str(metadata),'COMPLETED','0:0'] not in [line.split('|')[:3] for line in accounting.splitlines()]:
        print(f'Archive {metadata} has no successful terminal accounting record')
        return
    out = ROOT/f'results/carbonate_class{args.class_index}_frozen_controls_raw_evidence/archive{metadata}'
    if out.exists():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as temporary:
        staging = Path(temporary)
        descriptor = staging/f'receipt{metadata}.json'
        subprocess.run(['scp',f'battery-server:{remote}/{descriptor.name}',str(descriptor)],check=True)
        receipt = json.loads(descriptor.read_bytes())
        path = staging/f'archive{metadata}.zip'
        remote = f'{remote}/{path.name}'
        if receipt['archive']!=remote:
            raise ValueError('Foreign remote archive path')
        subprocess.run(['scp','battery-server:'+remote,str(path)],check=True)
        receipt.update(local_file=(out/path.name).relative_to(ROOT).as_posix(),metadata_accounting=accounting)
        report = audit_archive(path,receipt,package,config,source)
        (staging/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False))
        (staging/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
        staging.rename(out)
    print(json.dumps(report['checks']))


if __name__=='__main__':
    main()
