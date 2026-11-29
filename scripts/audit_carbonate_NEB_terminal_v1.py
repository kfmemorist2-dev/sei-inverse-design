"""Bind a terminal carbonate CI-NEB barrier to seven actual quantum images."""
import argparse
import io
import json
from pathlib import Path
import re
import tempfile
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
from ase.io import read
from ase.mep import NEB
from pymatgen.io.vasp import Incar

from audit_LiF_tight_seeded_NEB_v1 import geometry_equal
from collect_carbonate_NEB_terminal_v1 import JOBS, ROOT, sha, verify_archive
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import paw_signature, require_normal_gpu_termination, require_same_paw
from neb_profile_contract import classify_sampled_profile
from queue_dedicated_DFT_parity import charge_and_result
from vasp_runtime_precision_contract import require_actual_ediff


def quantum(leaf, static, signature):
    xml = (leaf/'vasprun.xml').read_bytes()
    require_same_paw(xml, signature)
    tree = ET.fromstring(xml)
    steps = tree.findall('calculation')
    runtime = {node.attrib['name']: node.text.strip() for node in tree.findall('parameters//i') if node.text}
    q = charge_and_result(leaf)
    atoms = read(leaf/'vasprun.xml', format='vasp-xml')
    if q['charge_e'] != -1 or q['NELECT'] != 446 or len(atoms) != 95:
        raise ValueError('Actual carbonate model differs')
    if not steps or any(not 0 < len(step.findall('scstep')) < int(runtime['NELM']) for step in steps):
        raise ValueError('Electronic convergence failed')
    if not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['stress_VASP_kbar']).all() or not np.isfinite(q['energy_eV']):
        raise ValueError('Nonfinite DFT derivatives')
    if float(runtime['ENMAX']) != 1050 or unshifted_gamma_mesh((leaf/'KPOINTS').read_text()) != [3,3,2]:
        raise ValueError('Actual cutoff or grid differs')
    if list(map(int, tree.find("kpoints/generation/v[@name='divisions']").text.split())) != [3,3,2]:
        raise ValueError('Runtime grid differs')
    if abs(atoms.get_potential_energy()-q['energy_eV']) > 1e-6 or not np.allclose(atoms.get_forces(),q['forces_eV_A'],atol=1e-7,rtol=0):
        raise ValueError('ASE and raw values differ')
    geometry_equal(atoms,read(leaf/'CONTCAR',format='vasp'))
    if static:
        expected = dict(IBRION=-1,NSW=0,NELM=180,ISPIN=1,ISYM=0,ISMEAR=0,ISIF=2)
        if len(steps)!=1 or any(int(runtime[k])!=v for k,v in expected.items()):
            raise ValueError('Static image runtime differs')
        if runtime['GGA'].upper()!='PE' or float(runtime['SIGMA'])!=.05 or any(runtime[k].upper() not in {'F','FALSE','.FALSE.'} for k in ('LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR')):
            raise ValueError('Image Hamiltonian differs')
        if Incar.from_file(leaf/'INCAR')['EDIFF'] != 1e-7:
            raise ValueError('Image INCAR EDIFF differs')
        outcar=(leaf/'OUTCAR').read_bytes()
        require_actual_ediff(outcar,1e-7,runtime['EDIFF'])
        require_normal_gpu_termination(outcar,(leaf/'vasp.stdout').read_bytes())
        geometry_equal(atoms,read(leaf/'POSCAR',format='vasp'))
    return atoms,q,sha(xml)


def audit(job, receipt_path):
    source=json.loads((ROOT/f'results/carbonate_NEB_terminal_archive_submission_{job}.json').read_bytes())
    receipt=json.loads(receipt_path.read_bytes())
    path=ROOT/receipt['local_file']
    fields=verify_archive(path,receipt,source)
    if fields['JobState']!='COMPLETED' or fields['ExitCode']!='0:0':
        raise ValueError('Successful scientific job required')
    index=JOBS[job]
    package=ROOT/f'deployment/carbonate_class{index}_NEB_GPU_v1'
    prefix=f'campaigns/charged_NEB_v2/Li2CO3_class{index}_VLi_minus1/job_{job}/'
    seed=json.loads((package/'audit.json').read_bytes())
    signature=paw_signature((package/'initial/vasprun.xml').read_bytes())
    with zipfile.ZipFile(path) as archive, tempfile.TemporaryDirectory() as temporary:
        work=Path(temporary)
        state=json.loads(archive.read(prefix+'status.json'))
        result=json.loads(archive.read(prefix+'result.json'))
        provenance=json.loads(archive.read(prefix+'provenance.json'))
        driver=archive.read(prefix+'executed_driver.py')
        if driver!=(ROOT/f'scripts/run_carbonate_class{index}_NEB_GPU_v1.py').read_bytes():
            raise ValueError('Executed driver differs')
        if state['job_id']!=str(job) or state['stage']!='CI_NEB_complete' or not result['force_converged'] or result['metadata']!=seed['metadata']:
            raise ValueError('Closed scientific state differs')
        if provenance['input_manifest_sha256']!=sha((package/'manifest.json').read_bytes()) or provenance['endpoint_audit']!=seed or provenance['GPU_backend']['binary_sha256']!='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698':
            raise ValueError('Frozen source or GPU identity differs')
        images=[]
        checks=[]
        for label in ('initial','final'):
            atoms,q,digest=quantum(package/label,False,signature)
            if digest!=seed['endpoints'][label]['XML_sha256'] or np.linalg.norm(q['forces_eV_A'],axis=1).max()>.025:
                raise ValueError('Endpoint gate failed')
            images.append(atoms)
            checks.append(dict(endpoint=label,XML_sha256=digest))
        images.insert(1,None)
        images[1:2]=[None]*5
        for image in range(1,6):
            candidates=[name for name in archive.namelist() if re.fullmatch(re.escape(prefix)+rf'image{image:02d}/call_\d+\.zip',name)]
            name=max(candidates,key=lambda n:int(Path(n).stem.split('_')[1]))
            call=int(Path(name).stem.split('_')[1])
            sidecar=json.loads(archive.read(name[:-4]+'.json'))
            leaf=work/f'image{image:02d}'
            leaf.mkdir()
            payload=archive.read(name)
            with zipfile.ZipFile(io.BytesIO(payload)) as raw:
                for filename in raw.namelist():
                    (leaf/filename).write_bytes(raw.read(filename))
            atoms,q,digest=quantum(leaf,True,signature)
            force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max())
            if not sidecar['success'] or sidecar['call']!=call or abs(sidecar['energy_eV']-q['energy_eV'])>1e-7 or abs(sidecar['max_force_eV_A']-force)>1e-7 or not np.allclose(sidecar['stress_GPa'],.1*q['stress_VASP_kbar'],atol=1e-7,rtol=0):
                raise ValueError('Raw call differs from sidecar')
            images[image]=atoms
            checks.append(dict(image=image,call=call,raw_archive_sha256=sha(payload),XML_sha256=digest))
        trajectory=archive.read(prefix+'climb.traj')
        final=read(io.BytesIO(trajectory),format='traj',index='-7:')
        for atoms,frame in zip(images,final,strict=True):
            geometry_equal(atoms,frame)
            if frame.constraints or abs(atoms.get_potential_energy()-frame.get_potential_energy())>1e-6 or not np.allclose(atoms.get_forces(),frame.get_forces(),atol=1e-7,rtol=0):
                raise ValueError('Final trajectory differs from raw quantum')
        energies=np.array([a.get_potential_energy() for a in images])
        force=float(np.linalg.norm(NEB(images,climb=True,method='improvedtangent',parallel=False).get_forces(),axis=1).max())
        log=archive.read(prefix+'climb.log').decode().splitlines()
        logged=float([line for line in log if line.startswith('FIRE:')][-1].split()[-1])
        if not np.isfinite(force) or force>.04 or abs(force-logged)>1e-6 or not np.allclose(energies,result['energies_eV'],atol=1e-7,rtol=0):
            raise ValueError('Reconstructed CI force/energy differs')
        forward=float(energies.max()-energies[0])
        reverse=float(energies.max()-energies[-1])
        if abs(forward-result['forward_barrier_eV'])>1e-7 or abs(reverse-result['reverse_barrier_eV'])>1e-7:
            raise ValueError('Reported barrier differs')
    return dict(source_job=job,source_archive_sha256=receipt['sha256'],raw_quantum_checks=checks,
                climb_trajectory_sha256=sha(trajectory),CI_fmax_eV_A=force,forward_barrier_eV=forward,
                reverse_barrier_eV=reverse,full_path_raw_accepted=True,sampled_profile=classify_sampled_profile(energies),
                size_convergence=False,complete_migration_network=False,ionic_conductivity_S_cm=None,
                analyzer_sha256=sha(Path(__file__).read_bytes()))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--job',type=int,choices=JOBS,required=True)
    parser.add_argument('--receipt',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    report=audit(args.job,args.receipt)
    with args.output.open('x',encoding='utf-8') as handle:
        json.dump(report,handle,indent=2,allow_nan=False)
    print(json.dumps({k:report[k] for k in ('CI_fmax_eV_A','forward_barrier_eV','reverse_barrier_eV')}))
