"""Independent quantum-output/trajectory reconstruction of the completed pilot."""
from pathlib import Path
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

ROOT=Path(__file__).resolve().parents[1]
JOB='Li3N_basal_tight_NEB_P40_v1_20261105'


def main():
    catalog=ROOT/'results/dedicated_checkpoints/20261105T163122Z/manifest.json'
    record=next(r for r in json.loads(catalog.read_text())['checkpoints'] if r['job']==JOB)
    archive=catalog.parent/record['local_file']
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Server checkpoint digest differs')
    out=ROOT/'results/Li3N_basal_tight_NEB_P40_v1';out.mkdir(exist_ok=False)
    with zipfile.ZipFile(archive) as z:
        prefix='campaigns/dedicated_charged_NEB_v1/'+JOB+'/'
        payload=z.read(prefix+'climb.traj');(out/'climb.traj').write_bytes(payload)
        result=json.loads(z.read('queue/'+JOB+'/result.json'))
        (out/'result.json').write_text(json.dumps(result,indent=2))
        images=read(out/'climb.traj',index='-7:');checks=[]
        for index in range(1,6):
            name=max(n for n in z.namelist() if n.startswith(prefix+f'image{index:02d}/call_') and n.endswith('.zip'))
            rawzip=z.read(name)
            with zipfile.ZipFile(io.BytesIO(rawzip)) as raw,tempfile.TemporaryDirectory() as tmp:
                folder=Path(tmp);xml=raw.read('vasprun.xml');(folder/'vasprun.xml').write_bytes(xml)
                for item in ['INCAR','KPOINTS']:(folder/item).write_bytes(raw.read(item))
                incar=Incar.from_file(folder/'INCAR');mesh=Kpoints.from_file(folder/'KPOINTS').kpts[0]
                if incar['ENCUT']!=950 or incar['EDIFF']!=1e-8 or list(mesh)!=[4,4,3] or incar.get('LHFCALC',False):raise ValueError('Actual tight image setting differs')
                quantum=charge_and_result(folder)
                atoms=read(folder/'vasprun.xml',format='vasp-xml')
                _,distance=find_mic(atoms.positions-images[index].positions,atoms.cell,pbc=True)
                if max(distance)>1e-6 or quantum['charge_e']!=-1 or quantum['NELECT']!=110 or not np.allclose(atoms.cell.array,images[index].cell.array,atol=1e-7,rtol=0):
                    raise ValueError('Actual image geometry/charge differs')
                de=abs(quantum['energy_eV']-images[index].get_potential_energy())
                df=float(abs(quantum['forces_eV_A']-images[index].get_forces()).max())
                if de>1e-6 or df>1e-7:raise ValueError('Trajectory differs from actual quantum derivatives')
                checks.append(dict(image=index,raw_call=name,raw_call_sha256=hashlib.sha256(rawzip).hexdigest(),
                    XML_sha256=hashlib.sha256(xml).hexdigest(),energy_difference_eV=de,maximum_force_difference_eV_A=df))
        source=ROOT/'results/charged_endpoint_pair_audit_v1/Li3N_VLi_minus1'
        for index,label in [(0,'initial'),(6,'final')]:
            atoms=read(source/label/'vasprun.xml',format='vasp-xml')
            _,distance=find_mic(atoms.positions-images[index].positions,atoms.cell,pbc=True)
            if max(distance)>1e-6 or abs(atoms.get_potential_energy()-images[index].get_potential_energy())>1e-6:
                raise ValueError('Audited endpoint changed')
        energies=np.array([atoms.get_potential_energy() for atoms in images])
        if not np.allclose(energies,result['energies_eV'],atol=1e-7,rtol=0):raise ValueError('Reported NEB energies differ')
        forces=NEB(images,climb=True,method='improvedtangent',parallel=False).get_forces()
        fmax=float(np.linalg.norm(forces,axis=1).max())
        if fmax>.005 or not result['force_converged']:raise ValueError('Tight interior CI force gate not met')
        report=dict(checks=checks,source_checkpoint=record,reconstructed_CI_fmax_eV_A=fmax,
            forward_barrier_eV=float(energies.max()-energies[0]),reverse_barrier_eV=float(energies.max()-energies[-1]),
            original_pilot_force_gate_accepted=True,tight_force_convergence=False,
            strict_interior_CI_force_gate_accepted=True,full_chain_including_refined_endpoints_checked=False,
            frozen_geometry_numerical_convergence=False,size_convergence=False,network_complete=False,
            conductivity_S_cm=None,production_transport_admitted=False,
            source_climb_trajectory_sha256=hashlib.sha256(payload).hexdigest(),
            limitation='Tight interior CI with original endpoints. Refined endpoints, sub-meV cut/k sensitivity, size and network still require independent checks.')
        (out/'audit.json').write_text(json.dumps(report,indent=2))
        text=(f"# alpha-Li₃N基面更严CI-NEB复核\n\n五个末次量子调用XML/SCF/q=-1/110/950eV/k4x4x3/EDIFF1e-8/几何/E/F均通过。重建中间图像CI投影最大力{fmax:.8f}eV/Å，过0.005门槛。两个端点仍为原粗端点。\n\n正/反势垒{report['forward_barrier_eV']:.8f}/{report['reverse_barrier_eV']:.8f}eV。尚须把真实精修端点与此路径一起检查；cut/k、尺寸、跨层网络和载流子统计未解决，无绝对电导率。\n")
        (out/'summary.md').write_text(text,encoding='utf-8')
        print(json.dumps({k:v for k,v in report.items() if k not in ['checks','source_checkpoint']}))


if __name__=='__main__':main()
