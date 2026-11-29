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
from collect_carbonate_NEB_terminal_v1 import ROOT, sha
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import paw_signature, require_normal_gpu_termination, require_same_paw
from neb_profile_contract import classify_sampled_profile
from queue_dedicated_DFT_parity import charge_and_result
from vasp_runtime_precision_contract import require_actual_ediff


def quantum(leaf, static, signature, *, nelect=446, atom_count=95, mesh=(3,3,2)):
    xml = (leaf/'vasprun.xml').read_bytes()
    require_same_paw(xml, signature)
    tree = ET.fromstring(xml)
    steps = tree.findall('calculation')
    runtime = {node.attrib['name']: node.text.strip() for node in tree.findall('parameters//i') if node.text}
    q = charge_and_result(leaf)
    atoms = read(leaf/'vasprun.xml', format='vasp-xml')
    if q['charge_e'] != -1 or q['NELECT'] != nelect or len(atoms) != atom_count:
        raise ValueError('Actual carbonate model differs')
    if not steps or any(not 0 < len(step.findall('scstep')) < int(runtime['NELM']) for step in steps):
        raise ValueError('Electronic convergence failed')
    if not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['stress_VASP_kbar']).all() or not np.isfinite(q['energy_eV']):
        raise ValueError('Nonfinite DFT derivatives')
    if float(runtime['ENMAX']) != 1050 or unshifted_gamma_mesh((leaf/'KPOINTS').read_text()) != list(mesh):
        raise ValueError('Actual cutoff or grid differs')
    if list(map(int, tree.find("kpoints/generation/v[@name='divisions']").text.split())) != list(mesh):
        raise ValueError('Runtime grid differs')
    if abs(atoms.get_potential_energy()-q['energy_eV']) > 1e-6 or not np.allclose(atoms.get_forces(),q['forces_eV_A'],atol=1e-7,rtol=0):
        raise ValueError('ASE and raw values differ')
    geometry_equal(atoms,read(leaf/'CONTCAR',format='vasp'))
    if static:
        expected = dict(IBRION=-1,NSW=0,NELM=240,ISPIN=1,ISYM=0,ISMEAR=0,ISIF=2)
        if len(steps)!=1 or any(int(runtime[k])!=v for k,v in expected.items()):
            raise ValueError('Static image runtime differs')
        if runtime['GGA'].upper()!='PE' or float(runtime['SIGMA'])!=.05 or any(runtime[k].upper() not in {'F','FALSE','.FALSE.'} for k in ('LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR')):
            raise ValueError('Image Hamiltonian differs')
        if Incar.from_file(leaf/'INCAR')['EDIFF'] != 1e-9:
            raise ValueError('Image INCAR EDIFF differs')
        outcar=(leaf/'OUTCAR').read_bytes()
        require_actual_ediff(outcar,1e-9,runtime['EDIFF'])
        require_normal_gpu_termination(outcar,(leaf/'vasp.stdout').read_bytes())
        geometry_equal(atoms,read(leaf/'POSCAR',format='vasp'))
    return atoms,q,sha(xml)



def main():
    folder=ROOT/'results/beta_Li3N_NEB_raw_20261115'
    receipt=json.loads((folder/'collection_receipt.json').read_bytes())
    path=ROOT/receipt['local_file']
    if path.stat().st_size!=receipt['bytes'] or sha(path.read_bytes())!=receipt['sha256']:
        raise ValueError('Archive differs')
    package=ROOT/'deployment/beta_Li3N_class0_NEB_GPU_v1'
    cfg=json.loads((package/'manifest.json').read_bytes())
    prefix='campaigns/charged_NEB_beta_Li3N_class0_v1/beta_Li3N_ideal_class0_VLi_minus1/job_195919/'
    signature=paw_signature((package/'endpoints/initial/vasprun.xml').read_bytes())
    images=[];checks=[]
    for endpoint in ('initial','final'):
        atoms,q,digest=quantum(package/'endpoints'/endpoint,False,signature,nelect=110,atom_count=31,mesh=(7,7,7))
        if np.linalg.norm(q['forces_eV_A'],axis=1).max()>.001:raise ValueError('Endpoint force gate failed')
        images.append(atoms);checks.append(dict(endpoint=endpoint,XML_sha256=digest))
    images[1:1]=[None]*5
    with zipfile.ZipFile(path) as z,tempfile.TemporaryDirectory() as tmp:
        for name,digest in cfg['files'].items():
            if sha(z.read('deployment/'+package.name+'/'+name))!=digest:raise ValueError('Frozen member differs')
        if z.read(prefix+'executed_driver.py')!=(package/'run.py').read_bytes():raise ValueError('Actual driver differs')
        result=json.loads(z.read(prefix+'result.json'))
        for i in range(1,6):
            candidates=[n for n in z.namelist() if re.fullmatch(re.escape(prefix)+rf'image{i:02d}/call_\d+\.zip',n)]
            n=max(candidates,key=lambda s:int(Path(s).stem.split('_')[1]))
            side=json.loads(z.read(n[:-4]+'.json'));payload=z.read(n)
            leaf=Path(tmp)/str(i);leaf.mkdir()
            with zipfile.ZipFile(io.BytesIO(payload)) as raw:
                if set(raw.namelist())-{'INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout'}:raise ValueError('Unexpected call payload')
                for name in raw.namelist():(leaf/name).write_bytes(raw.read(name))
            atoms,q,digest=quantum(leaf,True,signature,nelect=110,atom_count=31,mesh=(7,7,7))
            if not side['success'] or abs(side['energy_eV']-q['energy_eV'])>1e-7:raise ValueError('Actual call differs from sidecar')
            images[i]=atoms;checks.append(dict(image=i,XML_sha256=digest,raw_call_sha256=sha(payload)))
        trajectory=z.read(prefix+'climb.traj')
        frames=read(io.BytesIO(trajectory),format='traj',index='-7:')
        if len(frames)!=7:raise ValueError('Incomplete path')
        for atoms,frame in zip(images,frames):
            geometry_equal(atoms,frame)
            if abs(atoms.get_potential_energy()-frame.get_potential_energy())>1e-7 or not np.allclose(atoms.get_forces(),frame.get_forces(),atol=1e-7,rtol=0):raise ValueError('Raw trajectory mismatch')
        energies=np.array([a.get_potential_energy() for a in images])
        force=float(np.linalg.norm(NEB(images,climb=True,method='improvedtangent',parallel=False).get_forces(),axis=1).max())
        if force>.04 or not np.allclose(energies,result['energies_eV'],atol=1e-7,rtol=0):raise ValueError('Raw path not closed')
        if result['forward_barrier_eV'] is not None or result['reverse_barrier_eV'] is not None:raise ValueError('Expected unassigned barrier')
    report=dict(source_job=195919,raw_quantum_checks=checks,energies_eV=energies.tolist(),CI_fmax_eV_A=force,sampled_profile=classify_sampled_profile(energies),forward_barrier_eV=None,reverse_barrier_eV=None,endpoint_Hessians_verified=False,ionic_conductivity_S_cm=None)
    (folder/'independent_path_raw_audit.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(dict(CI_fmax_eV_A=force,sampled_profile=report['sampled_profile'])))
if __name__=='__main__':main()
