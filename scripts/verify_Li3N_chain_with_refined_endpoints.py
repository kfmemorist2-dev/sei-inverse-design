"""Check actual tight-NEB interior snapshots with independently refined endpoints.

No interior coordinate is interpolated or changed and no new quantum call is
claimed. A changed endpoint can alter NEB tangents, so the full chain must pass
the force criterion again before it is considered force-converged.
"""
from pathlib import Path
import hashlib
import io
import json
import tempfile
import zipfile
import numpy as np
from ase.io import read,write
from ase.geometry import find_mic
from ase.mep import NEB
from pymatgen.io.vasp import Incar,Kpoints
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import paw_signature,require_same_paw,require_normal_gpu_termination

ROOT=Path(__file__).resolve().parents[1]
JOB='Li3N_basal_tight_NEB_P40_v1_20261105'
ENDPOINT_JOB='Li3N_basal_tight_endpoints_P40_v1_20261105'


def signature(incar,kpoint):
    values={key:incar[key] for key in ['ENCUT','EDIFF','ISPIN','ISMEAR','SIGMA','GGA','LREAL','LASPH','ADDGRID','ISYM','NELECT']}
    for key in ['LHFCALC','LSORBIT','LNONCOLLINEAR','LDAU']:values[key]=incar.get(key,False)
    values['PREC']=str(incar['PREC']).upper()
    for key in ['NGX','NGY','NGZ','NGXF','NGYF','NGZF']:values[key]=incar.get(key)
    values['PSTRESS']=incar.get('PSTRESS',0);values['LDIPOL']=incar.get('LDIPOL',False);values['IDIPOL']=incar.get('IDIPOL',0)
    values['kmesh']=list(kpoint.kpts[0]);values['kpoint_style']=kpoint.style.name;values['kpoint_shift']=list(kpoint.kpts_shift)
    return values


def replay(root=ROOT, *, write_outputs=False):
    ROOT=root
    source=ROOT/'results/Li3N_basal_tight_NEB_P40_v1';audit=json.loads((source/'audit.json').read_text())
    if not audit['strict_interior_CI_force_gate_accepted']:raise ValueError('Tight interior raw audit not accepted')
    if hashlib.sha256((source/'climb.traj').read_bytes()).hexdigest()!=audit['source_climb_trajectory_sha256']:raise ValueError('Audited interior path changed')
    images=read(source/'climb.traj',index='-7:')
    record=audit['source_checkpoint'];archive=ROOT/'results/dedicated_checkpoints/20261105T163122Z'/record['local_file']
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Interior raw archive changed')
    with zipfile.ZipFile(archive) as z:
        provenance=json.loads(z.read('queue/'+JOB+'/provenance.json'));signatures=[]
        if [r['image'] for r in audit['checks']]!=[1,2,3,4,5] or len(images)!=7:
            raise ValueError('Incomplete NEB interior chain')
        paw=None
        for check in audit['checks']:
            raw_call=z.read(check['raw_call'])
            if hashlib.sha256(raw_call).hexdigest()!=check['raw_call_sha256']:
                raise ValueError('Interior raw call changed')
            with zipfile.ZipFile(io.BytesIO(raw_call)) as raw,tempfile.TemporaryDirectory() as tmp:
                signatures.append(signature(Incar.from_str(raw.read('INCAR').decode()),Kpoints.from_str(raw.read('KPOINTS').decode())))
                xml=raw.read('vasprun.xml')
                if hashlib.sha256(xml).hexdigest()!=check['XML_sha256']:raise ValueError('Interior XML changed')
                require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'))
                if paw is None:paw=paw_signature(xml)
                require_same_paw(xml,paw)
                folder=Path(tmp);(folder/'vasprun.xml').write_bytes(xml)
                quantum=charge_and_result(folder);atoms=read(folder/'vasprun.xml',format='vasp-xml')
                ref=images[check['image']]
                if quantum['charge_e']!=-1 or quantum['NELECT']!=110 or len(atoms)!=31:
                    raise ValueError('Interior charge or composition differs')
                if atoms.get_chemical_symbols()!=ref.get_chemical_symbols() or not np.allclose(atoms.cell.array,ref.cell.array,atol=1e-7,rtol=0):
                    raise ValueError('Interior species or fixed cell differs')
                if (max(find_mic(atoms.positions-ref.positions,atoms.cell,pbc=True)[1])>1e-6
                    or abs(quantum['energy_eV']-ref.get_potential_energy())>1e-7
                    or not np.allclose(quantum['forces_eV_A'],ref.get_forces(),atol=1e-7,rtol=0)):
                    raise ValueError('Interior trajectory is not the actual VASP snapshot')
    if any(s!=signatures[0] for s in signatures):raise ValueError('Interior quantum settings differ')
    original_endpoint_energies=[images[i].get_potential_energy() for i in [0,6]]
    endpoints=[]
    for index,label,stamp in [(0,'initial','20261105T115216Z'),(6,'final','20261105T115241Z')]:
        folder=ROOT/'results/dedicated_endpoint_audits'/stamp/ENDPOINT_JOB
        point_audit=json.loads((folder/'audit.json').read_text());point_provenance=json.loads((folder/'provenance.json').read_text())
        if not point_audit['endpoint_accepted'] or point_audit['max_force_eV_A']>.005:raise ValueError('Strict endpoint not accepted')
        if point_provenance['PAW_sha256']!=provenance['PAW_sha256']:raise ValueError('Interior/endpoint actual PAW hashes differ')
        raw_path=folder/(label+'_raw.zip')
        if hashlib.sha256(raw_path.read_bytes()).hexdigest()!=point_audit['raw_archive_sha256']:raise ValueError('Strict endpoint raw archive changed')
        with zipfile.ZipFile(raw_path) as raw,tempfile.TemporaryDirectory() as tmp:
            quantum_folder=Path(tmp);xml=raw.read('vasprun.xml');(quantum_folder/'vasprun.xml').write_bytes(xml)
            if hashlib.sha256(xml).hexdigest()!=point_audit['XML_sha256']:raise ValueError('Strict endpoint quantum output changed')
            require_same_paw(xml,paw)
            require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'))
            physical=signature(Incar.from_str(raw.read('INCAR').decode()),Kpoints.from_str(raw.read('KPOINTS').decode()))
            if physical!=signatures[0]:raise ValueError('Actual interior/endpoint quantum settings differ')
            quantum=charge_and_result(quantum_folder);atoms=read(quantum_folder/'vasprun.xml',format='vasp-xml')
            if quantum['NELECT']!=110 or quantum['charge_e']!=-1 or len(atoms)!=31:raise ValueError('Endpoint charge/composition differs')
            if atoms.get_chemical_symbols()!=images[index].get_chemical_symbols() or not np.allclose(atoms.cell.array,images[index].cell.array,atol=1e-7,rtol=0):raise ValueError('Endpoint atomic identity or fixed cell differs')
            _,distance=find_mic(atoms.positions-images[index].positions,atoms.cell,pbc=True)
            if max(distance)>.2:raise ValueError('Large endpoint displacement requires a fresh path review')
            maximum=float(np.linalg.norm(quantum['forces_eV_A'],axis=1).max())
            if abs(maximum-point_audit['max_force_eV_A'])>1e-7:raise ValueError('Actual endpoint force differs')
            endpoints.append(dict(endpoint=label,XML_sha256=point_audit['XML_sha256'],raw_archive_sha256=point_audit['raw_archive_sha256'],
                energy_eV=quantum['energy_eV'],max_force_eV_A=maximum,max_displacement_from_original_endpoint_A=float(max(distance)),
                actual_vacancy=point_audit['actual_vacancy_audit']['vacancy_site_in_pristine']))
            images[index]=atoms
    forces=NEB(images,climb=True,method='improvedtangent',parallel=False).get_forces()
    projected=float(np.linalg.norm(forces,axis=1).max());overall=max(projected,*(r['max_force_eV_A'] for r in endpoints))
    energies=np.array([a.get_potential_energy() for a in images]);accepted=overall<=.005
    out=ROOT/'results/Li3N_refined_endpoint_chain_v1'
    if write_outputs:out.mkdir(exist_ok=True)
    if write_outputs and (out/'analysis.json').exists() and not (out/'analysis_initial_signature.json').exists():
        (out/'analysis_initial_signature.json').write_bytes((out/'analysis.json').read_bytes())
    if (out/'verified_chain.traj').exists():
        saved=read(out/'verified_chain.traj',index=':')
        if len(saved)!=len(images):raise ValueError('Existing derived chain differs')
        for a,b in zip(saved,images):
            if a.get_chemical_symbols()!=b.get_chemical_symbols() or not np.allclose(a.positions,b.positions,atol=1e-10,rtol=0) or not np.allclose(a.cell.array,b.cell.array,atol=1e-10,rtol=0):raise ValueError('Existing derived chain geometry differs')
            if abs(a.get_potential_energy()-b.get_potential_energy())>1e-10 or not np.allclose(a.get_forces(),b.get_forces(),atol=1e-10,rtol=0):raise ValueError('Existing derived chain quantum values differ')
    elif write_outputs:write(out/'verified_chain.traj',images)
    else:raise ValueError('Missing retained derived trajectory')
    report=dict(source_tight_interior_audit_sha256=hashlib.sha256((source/'audit.json').read_bytes()).hexdigest(),
        source_trajectory_sha256=audit['source_climb_trajectory_sha256'],interior_snapshots=audit['checks'],endpoints=endpoints,
        same_quantum_method_and_fixed_cell_verified=True,actual_quantum_signature=signatures[0],PAW_sha256=provenance['PAW_sha256'],
        interior_positions_changed=False,interior_positions_interpolated=False,new_quantum_calculations_launched=0,
        optimizer_rerun_with_changed_endpoints=False,refined_chain_CI_fmax_eV_A=projected,
        full_chain_force_metric_eV_A=overall,full_chain_force_0p005_gate_accepted=accepted,
        forward_barrier_eV=float(energies.max()-energies[0]) if accepted else None,
        reverse_barrier_eV=float(energies.max()-energies[-1]) if accepted else None,
        endpoint_energy_shifts_from_original_meV=[1000*(energies[i]-e) for i,e in zip([0,6],original_endpoint_energies)],
        energies_eV=energies.tolist(),verified_chain_sha256=hashlib.sha256((out/'verified_chain.traj').read_bytes()).hexdigest(),
        frozen_geometry_cut_k_convergence=False,finite_size_or_full_3D_network_verified=False,
        ionic_conductivity_S_cm=None,production_transport_admitted=False,
        scope='Actual DFT snapshots at the original fixed 2x2x2 alpha-Li3N cell/qminus1; postchecked NEB tangents with refined endpoints. Not a new optimizer run or a conductivity label.')
    return report,images


def main():
    report,_=replay(write_outputs=True)
    (ROOT/'results/Li3N_refined_endpoint_chain_v1/analysis.json').write_text(json.dumps(report,indent=2))
    print(json.dumps({k:v for k,v in report.items() if k not in ['interior_snapshots','actual_quantum_signature']}))


if __name__=='__main__':main()
