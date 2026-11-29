"""Independently reconstruct the tighter seven-image path; partial calls admit no barrier."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,io,json,re,tempfile,zipfile
import xml.etree.ElementTree as ET
import ase
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from ase.mep import NEB
from pymatgen.io.vasp import Incar
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import paw_signature,require_same_paw,require_normal_gpu_termination
from gamma_mesh_contract import unshifted_gamma_mesh
from vasp_runtime_precision_contract import require_actual_ediff
from neb_profile_contract import classify_sampled_profile

ROOT=Path(__file__).resolve().parents[1]
JOB='LiF_tight_seeded_NEB_P40_v1_20261107'
def sha(data):return hashlib.sha256(data).hexdigest()

def geometry_equal(actual,expected):
    if actual.get_chemical_symbols()!=expected.get_chemical_symbols() or not np.allclose(actual.cell.array,expected.cell.array,atol=1e-7,rtol=0):raise ValueError('Actual cell/species differ')
    _,distance=find_mic(actual.positions-expected.positions,expected.cell,pbc=True)
    if max(distance)>1e-6:raise ValueError('Actual evaluated positions differ')

def raw_quantum(leaf,outcar,stdout,signature,endpoint=False):
    xml=(leaf/'vasprun.xml').read_bytes();tree=ET.fromstring(xml);inc=Incar.from_file(leaf/'INCAR')
    require_same_paw(xml,signature);require_normal_gpu_termination(outcar,stdout)
    def parameter(key):
        item=tree.find("parameters//i[@name='"+key+"']")
        if item is None:raise ValueError('Actual parameter missing: '+key)
        return item.text.strip()
    expected=dict(IBRION=2 if endpoint else -1,NSW=300 if endpoint else 0,ISPIN=1,ISYM=0,NELM=240,ISMEAR=0)
    if any(inc[k]!=v or int(parameter(k))!=v for k,v in expected.items()):raise ValueError('Actual tighter path/endpoint branch differs')
    if inc['ENCUT']!=1050 or float(parameter('ENMAX'))!=1050 or inc['EDIFF']!=1e-9 or str(inc['GGA']).upper()!='PE' or parameter('GGA').upper()!='PE' or float(parameter('SIGMA'))!=.05 or inc['SIGMA']!=.05:raise ValueError('Actual scalar PBE precision differs')
    precision=require_actual_ediff(outcar,1e-9,parameter('EDIFF'))
    if int(parameter('ISIF'))!=2 or unshifted_gamma_mesh((leaf/'KPOINTS').read_text())!=[3,3,3] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=[3,3,3]:raise ValueError('Actual fixed-cell/k mesh differs')
    for key in ['LHFCALC','LDAU','LSORBIT','LNONCOLLINEAR']:
        if parameter(key).upper() not in ['F','FALSE','.FALSE.']:raise ValueError('Actual Hamiltonian branch differs')
    if inc['LREAL'] is not False or not inc['LASPH'] or not inc['ADDGRID'] or str(inc['PREC']).lower()!='accurate':raise ValueError('Actual grid precision differs')
    calculations=tree.findall('calculation');iterations=[len(c.findall('scstep')) for c in calculations]
    if not iterations or any(n<=0 or n>=240 for n in iterations) or (not endpoint and len(iterations)!=1):raise ValueError('Unclosed SCF or moving NEB force geometry')
    q=charge_and_result(leaf)
    if q['charge_e']!=-1 or q['NELECT']!=268 or q['forces_eV_A'].shape!=(53,3) or not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['stress_VASP_kbar']).all():raise ValueError('Actual53atom/q-1/268e model differs')
    free=float(calculations[-1].find("energy/i[@name='e_fr_energy']").text)
    if not np.isfinite(q['energy_eV']) or abs(free-q['energy_eV'])/53>.0001:raise ValueError('Nonfinite or inconsistent energy derivative semantics')
    atoms=read(leaf/'vasprun.xml',format='vasp-xml')
    if len(atoms)!=53:raise ValueError('Actual atom count differs')
    if not endpoint:geometry_equal(atoms,read(leaf/'POSCAR',format='vasp'))
    if (leaf/'CONTCAR').exists():geometry_equal(atoms,read(leaf/'CONTCAR',format='vasp'))
    if abs(atoms.get_potential_energy()-q['energy_eV'])>1e-6 or not np.allclose(atoms.get_forces(),q['forces_eV_A'],atol=1e-7,rtol=0):raise ValueError('ASE/native energy or force order differs')
    proof=dict(XML_sha256=sha(xml),OUTCAR_sha256=sha(outcar),actual_charge_e=-1,actual_NELECT=268,
               actual_max_force_eV_A=float(np.linalg.norm(q['forces_eV_A'],axis=1).max()),
               all_SCF_steps_verified=True,normal_GPU_termination_verified=True,runtime_EDIFF_evidence=precision)
    return atoms,q,proof

def source_preflight():
    submitted=json.loads((ROOT/'results/LiF_tight_seeded_NEB_submission_v1.json').read_bytes());package=ROOT/submitted['package'];manifest=(package/'manifest.json').read_bytes();config=json.loads(manifest)
    if sha(manifest)!=submitted['package_manifest_sha256'] or config['EDIFF_eV']!=1e-9 or config['climb_force_limit_eV_A']!=.01 or config['intermediate_images']!=5:raise ValueError('Submitted tighter path contract differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen path input/helper differs')
    audit=json.loads((package/'audit.json').read_bytes());signature=paw_signature((package/'initial/vasprun.xml').read_bytes());endpoints=[];proofs=[]
    if not audit['ready_for_pilot_NEB']:raise ValueError('Actual source pair was not admitted')
    for label in ['initial','final']:
        leaf=package/label;atoms,q,proof=raw_quantum(leaf,(leaf/'OUTCAR').read_bytes(),(leaf/'vasp.stdout').read_bytes(),signature,True)
        pair=audit['endpoints'][label]
        if proof['XML_sha256']!=pair['XML_sha256'] or sha((leaf/'CONTCAR').read_bytes())!=pair['CONTCAR_sha256'] or proof['actual_max_force_eV_A']>.0005 or abs(proof['actual_max_force_eV_A']-pair['max_force_eV_A'])>1e-10:raise ValueError('Actual strict endpoint audit binding differs')
        endpoints.append(atoms);proofs.append(dict(endpoint=label,**proof))
    geometry_equal(read(package/'initial/CONTCAR',format='vasp'),endpoints[0]);geometry_equal(read(package/'final/CONTCAR',format='vasp'),endpoints[1])
    if endpoints[0].get_chemical_symbols()!=endpoints[1].get_chemical_symbols() or not np.allclose(endpoints[0].cell.array,endpoints[1].cell.array,atol=1e-7,rtol=0):raise ValueError('Paired physical identities differ')
    if abs(endpoints[1].get_potential_energy()-endpoints[0].get_potential_energy())>.0005:raise ValueError('Equivalent endpoints exceed0.5meV difference')
    if sha((package/'source_closed_path.traj').read_bytes())!=submitted['source_trajectory_sha256']:raise ValueError('Actual path seed fingerprint differs')
    source=read(package/'source_closed_path.traj',index='-7:')
    if len(source)!=7:raise ValueError('Seven source seed images required')
    for image in source:
        if image.get_chemical_symbols()!=endpoints[0].get_chemical_symbols() or not np.allclose(image.cell.array,endpoints[0].cell.array,atol=1e-7,rtol=0) or image.constraints:raise ValueError('Actual seed model differs')
    return package,config,submitted,signature,endpoints,proofs

def audit(checkpoint_manifest=None,allow_incomplete=False):
    package,config,submitted,signature,endpoints,endpoint_proofs=source_preflight()
    report=dict(job=JOB,package_manifest_sha256=sha((package/'manifest.json').read_bytes()),actual_tight_endpoints_raw_reaudited=endpoint_proofs,
                source_path_seed_lineage_verified=True,actual_new_force_calls_raw_verified=0,full_tight_path_raw_accepted=False,
                forward_barrier_eV=None,reverse_barrier_eV=None,endpoint_Hessian_verified=False,transition_state_Hessian_verified=False,
                cutoff_kpoint_path_convergence=False,size_convergence=False,complete_kinetic_network=False,
                ionic_conductivity_S_cm=None,production_transport_admitted=False,old_barrier_replaced=False)
    checks=[]
    if checkpoint_manifest is not None:
        record=next(v for v in json.loads(checkpoint_manifest.read_bytes())['checkpoints'] if v['job']==JOB);archive=checkpoint_manifest.parent/record['local_file']
        if archive.stat().st_size!=record['bytes'] or sha(archive.read_bytes())!=record['sha256'] or record['licensed_PAW_or_binaries_included']:raise ValueError('Actual checkpoint transfer differs')
        prefix='campaigns/dedicated_charged_NEB_v1/'+JOB+'/';queue='queue/'+JOB+'/'
        with zipfile.ZipFile(archive) as z:
            if any(Path(n).name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'} or '..' in Path(n).parts or n.startswith('/') for n in z.namelist()):raise ValueError('Unexpected public checkpoint members')
            provenance=json.loads(z.read(queue+'provenance.json'));state=json.loads(z.read(queue+'status.json'));seed=json.loads(z.read(queue+'seeded_path.json'))
            if provenance['manifest']!=config or provenance['PAW_sha256']!=config['PAW_sha256'] or provenance['backend_approval']['binary_sha256']!=config['required_GPU_binary_sha256'] or not provenance['backend_approval']['accepted']:raise ValueError('Actual seeded GPU contract differs')
            if z.read(queue+'executed_script.py')!=(package/'queue_dedicated_seeded_pair_NEB_v1.py').read_bytes() or b'GPU_KERNEL_EXECUTED' not in z.read(queue+'GPU_kernel_proof.txt'):raise ValueError('Actual frozen worker/kernel proof differs')
            if state['pid']!=submitted['controller_pid'] or state['CPU_scientific_fallback'] or state['physical_gpu']!=1 or state['GPU_UUID']!=provenance['GPU_UUID']:raise ValueError('Actual queue source identity differs')
            if seed['source_trajectory_sha256']!=submitted['source_trajectory_sha256'] or not seed['tight_endpoints_replaced'] or seed['old_image_energies_or_forces_reused'] or seed['EDIFF_eV']!=1e-9 or seed['climb_fmax_eV_A']!=.01:raise ValueError('Actual path seeding semantics differ')
            closed=state['stage']=='CI_NEB_complete'
            if not closed and not allow_incomplete:raise ValueError('Tight CI path is not closed; no barrier can be admitted')
            final_atoms={}
            for image in range(1,6):
                candidates=[]
                for name in z.namelist():
                    match=re.fullmatch(re.escape(prefix)+rf'image{image:02d}/call_([0-9]+)\.zip',name)
                    if match:candidates.append((int(match[1]),name))
                if not candidates:
                    if closed:raise ValueError('Missing final raw quantum image')
                    continue
                number,name=max(candidates);payload=z.read(name);sidecar=json.loads(z.read(name[:-4]+'.json'))
                if not sidecar['success'] or sidecar['call']!=number:raise ValueError('Selected quantum force call failed')
                with zipfile.ZipFile(io.BytesIO(payload)) as raw,tempfile.TemporaryDirectory() as tmp:
                    if any(Path(n).name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'} for n in raw.namelist()):raise ValueError('Unexpected raw quantum payload')
                    leaf=Path(tmp)
                    for item in ['INCAR','KPOINTS','POSCAR','vasprun.xml','CONTCAR']:
                        if item in raw.namelist():(leaf/item).write_bytes(raw.read(item))
                    atoms,q,proof=raw_quantum(leaf,raw.read('OUTCAR'),raw.read('vasp.stdout'),signature)
                    if atoms.get_chemical_symbols()!=endpoints[0].get_chemical_symbols() or not np.allclose(atoms.cell.array,endpoints[0].cell.array,atol=1e-7,rtol=0):raise ValueError('NEB image changed source cell/species')
                    # The frozen worker records charge but not NELECT in call JSON.
                    # The actual XML electron count is always checked above.
                    if 'NELECT' in sidecar and sidecar['NELECT']!=268:raise ValueError('Reported electron count differs')
                    if abs(sidecar['energy_eV']-q['energy_eV'])>1e-7 or sidecar['charge_e']!=-1 or abs(sidecar['max_force_eV_A']-proof['actual_max_force_eV_A'])>1e-7:raise ValueError('Actual force-call report differs')
                    final_atoms[image]=atoms;checks.append(dict(image=image,call=number,raw_call=name,raw_call_sha256=sha(payload),sidecar_NELECT_present='NELECT' in sidecar,**proof))
            report.update(source_checkpoint=record,actual_new_force_calls_raw_verified=len(checks),raw_checks=checks,source_state=state['stage'],
                          precondition_at_new_precision_recomputed=False,actual_source_ASE_version=provenance['ase_version'],
                          quantum_call_selection='Latest completed call per image; historical calls are retained but not all reaudited')
            if closed:
                result=json.loads(z.read(queue+'result.json'))
                if not result['force_converged'] or result['EDIFF_eV']!=1e-9 or result['climb_fmax_eV_A']!=.01 or result['seed_trajectory_sha256']!=submitted['source_trajectory_sha256'] or result['metadata']!=config['metadata']:raise ValueError('Actual closed CI target/result differs')
                trajectory=z.read(prefix+'climb.traj')
                with tempfile.TemporaryDirectory() as tmp:
                    path=Path(tmp)/'climb.traj';path.write_bytes(trajectory);images=read(path,index='-7:')
                if len(images)!=7 or any(a.constraints for a in images):raise ValueError('Seven unconstrained final images required')
                for index,actual in [(0,endpoints[0]),(6,endpoints[1])]+list(final_atoms.items()):
                    geometry_equal(actual,images[index])
                    if abs(actual.get_potential_energy()-images[index].get_potential_energy())>1e-6 or not np.allclose(actual.get_forces(),images[index].get_forces(),atol=1e-7,rtol=0):raise ValueError('Final trajectory energy/forces differ from actual raw quantum')
                energies=np.asarray([a.get_potential_energy() for a in images]);projected=NEB(images,climb=True,method='improvedtangent',parallel=False).get_forces();force=float(np.linalg.norm(projected,axis=1).max())
                if not np.isfinite(force) or force>.01 or not np.allclose(energies,result['energies_eV'],atol=1e-7,rtol=0):raise ValueError('Reconstructed final full-chain CI force/energies fail')
                forward=float(energies.max()-energies[0]);reverse=float(energies.max()-energies[-1])
                if abs(forward-result['forward_barrier_eV'])>1e-7 or abs(reverse-result['reverse_barrier_eV'])>1e-7:raise ValueError('Reported tight path barrier differs')
                report.update(full_tight_path_raw_accepted=True,forward_barrier_eV=forward,reverse_barrier_eV=reverse,
                              reconstructed_CI_fmax_eV_A=force,CI_force_target_eV_A=.01,energies_eV=energies.tolist(),
                              source_climb_trajectory_sha256=sha(trajectory),sampled_energy_profile=classify_sampled_profile(energies))
    report.update(analyzer_sha256=sha(Path(__file__).read_bytes()),audit_ASE_version=ase.__version__,
                  runtime_precision_contract_sha256=sha((ROOT/'scripts/vasp_runtime_precision_contract.py').read_bytes()),checked_utc=datetime.now(timezone.utc).isoformat())
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();group=p.add_mutually_exclusive_group(required=True);group.add_argument('--source-only',action='store_true');group.add_argument('--checkpoint-manifest',type=Path);p.add_argument('--allow-incomplete',action='store_true');p.add_argument('--output',required=True,type=Path);args=p.parse_args()
    if args.output.exists():raise ValueError('Do not overwrite prior evidence')
    result=audit(args.checkpoint_manifest,args.allow_incomplete);args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8');args.output.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(actual_endpoint_outputs_verified=2,actual_new_force_calls_raw_verified=result['actual_new_force_calls_raw_verified'],full_tight_path_accepted=result['full_tight_path_raw_accepted'])))
