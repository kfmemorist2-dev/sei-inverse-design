"""Reconstruct a closed dedicated NEB from actual quantum calls and endpoints."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import hashlib
import io
import json
import tempfile
import zipfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from ase.mep import NEB
from pymatgen.io.vasp import Incar,Kpoints
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import paw_signature, require_same_paw, require_normal_gpu_termination
from neb_profile_contract import classify_sampled_profile

ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser();p.add_argument('--job',required=True);p.add_argument('--package',required=True)
    p.add_argument('--checkpoint-manifest',type=Path,required=True);args=p.parse_args()
    record=next(r for r in json.loads(args.checkpoint_manifest.read_text())['checkpoints'] if r['job']==args.job)
    archive=args.checkpoint_manifest.parent/record['local_file']
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Scientific checkpoint differs')
    package=ROOT/'deployment'/args.package;manifest=json.loads((package/'manifest.json').read_text());meta=manifest['metadata']
    for name,digest in manifest['files'].items():
        if hashlib.sha256((package/name).read_bytes()).hexdigest()!=digest:raise ValueError('Frozen endpoint package differs')
    endpoint_paw=paw_signature((package/'initial/vasprun.xml').read_bytes())
    require_same_paw((package/'final/vasprun.xml').read_bytes(),endpoint_paw)
    prefix='campaigns/dedicated_charged_NEB_v1/'+args.job+'/'
    out=ROOT/'results/dedicated_NEB_raw_audits'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')/args.job;out.mkdir(parents=True)
    checks=[]
    with zipfile.ZipFile(archive) as z:
        provenance=json.loads(z.read('queue/'+args.job+'/provenance.json'))
        if provenance['manifest']!=manifest or provenance['PAW_sha256']!=manifest['PAW_sha256']:raise ValueError('Actual NEB physical contract differs')
        state=json.loads(z.read('queue/'+args.job+'/status.json'));result=json.loads(z.read('queue/'+args.job+'/result.json'))
        if state['stage']!='CI_NEB_complete' or not result['force_converged']:raise ValueError('NEB did not finish converged')
        payload=z.read(prefix+'climb.traj');(out/'climb.traj').write_bytes(payload);images=read(out/'climb.traj',index='-7:')
        if len(images)!=manifest['intermediate_images']+2:raise ValueError('Wrong image count')
        def compare(actual,index):
            _,distance=find_mic(actual.positions-images[index].positions,actual.cell,pbc=True)
            if actual.get_chemical_symbols()!=images[index].get_chemical_symbols() or not np.allclose(actual.cell.array,images[index].cell.array,atol=1e-7,rtol=0) or max(distance)>1e-6:raise ValueError('Actual image geometry differs')
            if abs(actual.get_potential_energy()-images[index].get_potential_energy())>1e-6 or not np.allclose(actual.get_forces(),images[index].get_forces(),atol=1e-7,rtol=0):raise ValueError('Trajectory quantum derivatives differ')
        for index in range(1,len(images)-1):
            name=max(n for n in z.namelist() if n.startswith(prefix+f'image{index:02d}/call_') and n.endswith('.zip'))
            rawzip=z.read(name)
            with zipfile.ZipFile(io.BytesIO(rawzip)) as raw,tempfile.TemporaryDirectory() as tmp:
                leaf=Path(tmp)
                for item in ['vasprun.xml','INCAR','KPOINTS']:(leaf/item).write_bytes(raw.read(item))
                incar=Incar.from_file(leaf/'INCAR');k=Kpoints.from_file(leaf/'KPOINTS')
                if incar['ENCUT']!=meta['ENCUT_eV'] or list(k.kpts[0])!=meta['kmesh'] or k.style.name!='Gamma' or any(k.kpts_shift):raise ValueError('Actual cut/k settings differ')
                if incar['EDIFF']!=result.get('EDIFF_eV',1e-7) or incar['IBRION']!=-1 or incar['NSW']!=0 or incar['ISPIN']!=1 or incar.get('LHFCALC',False) or str(incar['GGA']).upper()!='PE':raise ValueError('Actual electronic method differs')
                actual_paw=require_same_paw((leaf/'vasprun.xml').read_bytes(),endpoint_paw)
                require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'))
                quantum=charge_and_result(leaf)
                if quantum['charge_e']!=meta['charge_e'] or quantum['NELECT']!=meta['NELECT'] or len(quantum['forces_eV_A'])!=meta['atoms']:raise ValueError('Actual charge/composition differs')
                compare(read(leaf/'vasprun.xml',format='vasp-xml'),index)
                checks.append(dict(image=index,raw_call=name,raw_call_sha256=hashlib.sha256(rawzip).hexdigest(),XML_sha256=hashlib.sha256((leaf/'vasprun.xml').read_bytes()).hexdigest(),all_SCF_steps_passed=True,actual_XML_PAW_signature=actual_paw,normal_VASP_termination=True))
        endpoint_forces=[]
        for index,label in [(0,'initial'),(len(images)-1,'final')]:
            leaf=package/label;quantum=charge_and_result(leaf)
            if quantum['charge_e']!=meta['charge_e'] or quantum['NELECT']!=meta['NELECT']:raise ValueError('Endpoint charge differs')
            actual=read(leaf/'vasprun.xml',format='vasp-xml');compare(actual,index);endpoint_forces.append(float(np.linalg.norm(quantum['forces_eV_A'],axis=1).max()))
        energies=np.array([a.get_potential_energy() for a in images]);forces=NEB(images,climb=True,method='improvedtangent',parallel=False).get_forces()
        maximum=float(np.linalg.norm(forces,axis=1).max());target=result.get('climb_fmax_eV_A',.04)
        if maximum>target or max(endpoint_forces)>target or not np.allclose(energies,result['energies_eV'],atol=1e-7,rtol=0):raise ValueError('Full pilot chain force/energy gate failed')
        forward=float(energies.max()-energies[0]);reverse=float(energies.max()-energies[-1])
        if abs(forward-result['forward_barrier_eV'])>1e-7 or abs(reverse-result['reverse_barrier_eV'])>1e-7:raise ValueError('Reported barriers differ')
    report=dict(job=args.job,phase=meta['phase'],source_checkpoint=record,package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),
        metadata=meta,actual_PAW_sha256=manifest['PAW_sha256'],raw_checks=checks,energies_eV=energies.tolist(),
        actual_XML_PAW_signature=endpoint_paw,all_final_image_XML_PAW_identities_match_endpoints=True,
        PAW_file_hash_scope='Recorded worker provenance; actual per-image XML metadata independently matched to both frozen endpoints',
        endpoint_max_forces_eV_A=endpoint_forces,reconstructed_CI_fmax_eV_A=maximum,CI_force_target_eV_A=target,
        full_pilot_force_gate_accepted=True,forward_barrier_eV=forward,reverse_barrier_eV=reverse,
        source_climb_trajectory_sha256=hashlib.sha256(payload).hexdigest(),cutoff_kpoint_path_convergence=False,
        size_convergence=False,complete_kinetic_network=False,ionic_conductivity_S_cm=None,production_transport_admitted=False,
        sampled_energy_profile=classify_sampled_profile(energies),profile_contract_sha256=hashlib.sha256((Path(__file__).parent/'neb_profile_contract.py').read_bytes()).hexdigest())
    (out/'audit.json').write_text(json.dumps(report,indent=2,allow_nan=False));(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    (out/'executed_identity_contract.py').write_bytes((Path(__file__).parent/'neb_raw_identity_contract.py').read_bytes())
    (out/'executed_profile_contract.py').write_bytes((Path(__file__).parent/'neb_profile_contract.py').read_bytes())
    interpretation=('已解析内部采样能量峰，仍属于指定路径试算。' if report['sampled_energy_profile']['positive_interior_energy_maximum_resolved'] else '最高采样能量落在端点附近，尚未解析正的内部能量峰，不能据此认定零激活能或无势垒迁移。')
    (out/'summary.md').write_text(f"# {meta['phase']} 指定体相空位路径复核\n\n实际末次五个中间像、两个端点的XML/SCF/电荷/几何/能量/力均通过。CI投影最大力{maximum:.8f}eV/Å，有限采样链相对初/终态的最大能量差{forward:.8f}/{reverse:.8f}eV。{interpretation}\n\n这是指定带电缺陷及固定晶胞的试算；局部极小与过渡态Hessian、cut/k、尺寸和完整动力学网络尚未验收，无绝对电导率。\n",encoding='utf-8')
    print(json.dumps(dict(output=str(out.relative_to(ROOT)),forward_eV=forward,reverse_eV=reverse,CI_fmax_eV_A=maximum)))


if __name__=='__main__':main()
