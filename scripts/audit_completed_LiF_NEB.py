"""Reconstruct the closed 53atom LiF CI-NEB from independent raw force calls."""
from pathlib import Path
import hashlib
import io
import json
import tempfile
import zipfile
import ase
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from ase.mep import NEB
from pymatgen.io.vasp import Incar,Kpoints
from queue_dedicated_DFT_parity import charge_and_result

ROOT=Path(__file__).resolve().parents[1]


def main():
    catalog=json.loads((ROOT/'results/server_bundles/manifest_latest.json').read_text())
    record=next(r for r in catalog['archives'] if r.get('kind')=='charged_NEB_closed_calls' and r['phase']=='LiF_VLi_minus1' and 'job_194815_' in r['file'])
    archive=ROOT/'results/server_bundles'/record['file']
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Source archive transfer differs')
    source=ROOT/'results/charged_endpoint_pair_audit_v1/LiF_VLi_minus1'
    endpoint_audit=json.loads((source/'audit.json').read_text());meta=endpoint_audit['metadata']
    if not endpoint_audit['ready_for_pilot_NEB'] or meta['NELECT']!=268 or meta['atoms']!=53 or meta['charge_e']!=-1:raise ValueError('Wrong charged endpoint pair')
    out=ROOT/'results/LiF_NEB_GPU_194815';out.mkdir(exist_ok=True)
    if any(out.iterdir()):raise ValueError('Audit output is already populated; preserve it')
    prefix='campaigns/charged_NEB_v2/LiF_VLi_minus1/job_194815/'
    with zipfile.ZipFile(archive) as z:
        result=json.loads(z.read(prefix+'result.json'));status=json.loads(z.read(prefix+'status.json'));provenance=json.loads(z.read(prefix+'provenance.json'))
        if status['stage']!='CI_NEB_complete' or not result['force_converged']:raise ValueError('Closed task did not pass its CI force gate')
        declared=json.loads(json.dumps(provenance['endpoint_audit']));local=json.loads(json.dumps(endpoint_audit));aliases=[]
        for label in ['initial','final']:
            left=declared['endpoints'][label]['archive'];right=local['endpoints'][label]['archive']
            if left['sha256']!=right['sha256']:raise ValueError('Endpoint archive content differs')
            aliases.append(dict(endpoint=label,source_archive=left.pop('file'),local_archive=right.pop('file'),sha256=left['sha256']))
        if declared!=local or result['metadata']!=meta:raise ValueError('Actual source contract differs')
        if provenance['GPU_backend']['binary_sha256']!='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698':raise ValueError('Actual backend differs')
        trajectory=z.read(prefix+'climb.traj');(out/'climb.traj').write_bytes(trajectory)
        images=read(out/'climb.traj',index='-7:')
        if len(images)!=7:raise ValueError('Wrong closed path image count')
        checks=[]
        for index in range(1,6):
            name=max(n for n in z.namelist() if n.startswith(prefix+f'image{index:02d}/call_') and n.endswith('.zip'))
            payload=z.read(name)
            with zipfile.ZipFile(io.BytesIO(payload)) as raw,tempfile.TemporaryDirectory() as tmp:
                folder=Path(tmp)
                for item in ['vasprun.xml','INCAR','KPOINTS']:(folder/item).write_bytes(raw.read(item))
                quantum=charge_and_result(folder);atoms=read(folder/'vasprun.xml',format='vasp-xml')
                incar=Incar.from_file(folder/'INCAR');mesh=Kpoints.from_file(folder/'KPOINTS').kpts[0]
                if incar['ENCUT']!=meta['ENCUT_eV'] or list(mesh)!=meta['kmesh'] or incar.get('LHFCALC',False):raise ValueError('Actual image physical setting differs')
                if quantum['charge_e']!=-1 or quantum['NELECT']!=268 or len(atoms)!=53:raise ValueError('Actual image charge/composition differs')
                if atoms.get_chemical_symbols()!=images[index].get_chemical_symbols() or not np.allclose(atoms.cell.array,images[index].cell.array,atol=1e-7,rtol=0):raise ValueError('Image cell/atomic identities differ')
                _,distance=find_mic(atoms.positions-images[index].positions,atoms.cell,pbc=True)
                de=abs(quantum['energy_eV']-images[index].get_potential_energy());df=float(np.max(np.abs(quantum['forces_eV_A']-images[index].get_forces())))
                if max(distance)>1e-6 or de>1e-6 or df>1e-7:raise ValueError('Closed trajectory differs from actual quantum state')
                if b'OpenACC runtime initialized' not in raw.read('vasp.stdout'):raise ValueError('Actual native GPU runtime evidence absent')
                checks.append(dict(image=index,raw_call=name,raw_call_sha256=hashlib.sha256(payload).hexdigest(),
                    XML_sha256=hashlib.sha256(raw.read('vasprun.xml')).hexdigest(),energy_difference_eV=de,max_force_component_difference_eV_A=df))
        for index,label in [(0,'initial'),(6,'final')]:
            xml=source/label/'vasprun.xml'
            if hashlib.sha256(xml.read_bytes()).hexdigest()!=endpoint_audit['endpoints'][label]['XML_sha256']:raise ValueError('Audited endpoint raw data changed')
            quantum=charge_and_result(xml.parent);atoms=read(xml,format='vasp-xml')
            if quantum['charge_e']!=-1 or quantum['NELECT']!=268:raise ValueError('Actual endpoint charge differs')
            _,distance=find_mic(atoms.positions-images[index].positions,atoms.cell,pbc=True)
            if max(distance)>1e-6 or abs(quantum['energy_eV']-images[index].get_potential_energy())>1e-6:raise ValueError('Fixed endpoint changed')
        energies=np.array([a.get_potential_energy() for a in images])
        if not np.allclose(energies,result['energies_eV'],atol=1e-7,rtol=0):raise ValueError('Reported barrier energy values differ')
        projected=NEB(images,climb=True,method='improvedtangent',parallel=False).get_forces()
        maximum=float(np.linalg.norm(projected,axis=1).max())
        if maximum>.04:raise ValueError('Reconstructed CI force exceeds original gate')
    report=dict(source_archive=record,checks=checks,endpoint_archive_name_aliases=aliases,forward_barrier_eV=float(energies.max()-energies[0]),
        reverse_barrier_eV=float(energies.max()-energies[-1]),reconstructed_CI_fmax_eV_A=maximum,
        original_pilot_force_gate_accepted=True,NELECT=268,charge_e=-1,atoms=53,
        source_ASE_version=provenance['ase_version'],audit_ASE_version=ase.__version__,
        source_climb_trajectory_sha256=hashlib.sha256(trajectory).hexdigest(),
        frozen_geometry_numerical_convergence=False,size_convergence=False,network_complete=False,
        ionic_conductivity_S_cm=None,production_transport_admitted=False,
        scope='3x3x3 53atom single bulk Li-vacancy path, not the paper heterointerface pathway or absolute conductivity')
    (out/'audit.json').write_text(json.dumps(report,indent=2));(out/'result.json').write_text(json.dumps(result,indent=2))
    (out/'summary.md').write_text(f"# LiF体相空位CI-NEB试算\n\n实际五个末次量子调用及两个已审计端点均与最终7图像一致。q=-1、NELECT268、53原子；重建CI投影最大力{maximum:.8f}eV/Å，过原0.04门槛。\n\n正/反势垒{report['forward_barrier_eV']:.8f}/{report['reverse_barrier_eV']:.8f}eV。仍需cut/k、尺寸/电荷和迁移网络验证；没有绝对电导率或原文异质界面复现声明。\n",encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k not in ['checks','source_archive']}))


if __name__=='__main__':main()
