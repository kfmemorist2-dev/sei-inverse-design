"""Pair actual tight endpoints and freeze a new path calculation, reusing only geometry."""
from pathlib import Path
from contextlib import closing
import argparse,hashlib,io,json,sqlite3,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_normal_gpu_termination,require_same_paw
from audit_LiF_symmetry_generator_outputs import gpu_activity
from vasp_runtime_precision_contract import require_actual_ediff

ROOT=Path(__file__).resolve().parents[1]
JOB='LiF_tight_endpoints_P40_v1_20261107'
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('--checkpoint-manifest',type=Path,required=True);p.add_argument('--initial-audit',type=Path,required=True);p.add_argument('--final-audit',type=Path,required=True);args=p.parse_args()
    package=ROOT/'deployment/LiF_tight_endpoints_v1';config=json.loads((package/'manifest.json').read_bytes());meta=config['metadata']
    submission=json.loads((ROOT/'results/LiF_tight_endpoints_submission.json').read_bytes())
    if sha((package/'manifest.json').read_bytes())!=submission['package_manifest_sha256']:raise ValueError('Tight endpoint package differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen tight input differs')
    checkpoint=next(r for r in json.loads(args.checkpoint_manifest.read_bytes())['checkpoints'] if r['job']==JOB)
    archive=args.checkpoint_manifest.parent/checkpoint['local_file']
    if archive.stat().st_size!=checkpoint['bytes'] or sha(archive.read_bytes())!=checkpoint['sha256'] or checkpoint['licensed_PAW_or_binaries_included']:raise ValueError('Actual terminal endpoint transfer differs')
    old=ROOT/'results/LiF_NEB_GPU_194815';prior=json.loads((old/'audit.json').read_bytes());trajectory=(old/'climb.traj').read_bytes()
    if sha(trajectory)!=prior['source_climb_trajectory_sha256'] or not prior['original_pilot_force_gate_accepted']:raise ValueError('Require the actual audited original closed path')
    perfect=Structure.from_file(package/'perfect_reference_POSCAR');symmetry=SpacegroupAnalyzer(perfect,symprec=1e-5).get_symmetry_dataset()
    if symmetry.equivalent_atoms[meta['vacancy_site_in_perfect']]!=symmetry.equivalent_atoms[meta['final_vacancy_site_in_perfect']]:raise ValueError('Expected equivalent Li vacancy sites')
    with closing(sqlite3.connect(ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite')) as connection:
        bound=connection.execute("SELECT count(*) FROM calculation_geometry g JOIN calculation_record c ON c.id=g.calculation_id WHERE g.raw_structure_sha256=? AND c.calculation_type='native_elastic_halfstep'",(meta['parent_CONTCAR_sha256'],)).fetchone()[0]
    if bound!=1:raise ValueError('Endpoint lattice not bound to admitted actual LiF elastic parent')
    output=ROOT/'deployment/LiF_tight_seeded_NEB_P40_v1';output.mkdir(exist_ok=False);rows={};atoms=[]
    prefix='queue/'+JOB+'/'
    with zipfile.ZipFile(archive) as outer:
        state=json.loads(outer.read(prefix+'status.json'));provenance=json.loads(outer.read(prefix+'provenance.json'));backend=json.loads(outer.read(prefix+'backend_approval.json'))
        if state['stage']!='complete_requires_identity_and_size_comparison' or provenance['package']!=config or provenance['PAW_sha256']!=config['expected_PAW_sha256'] or sha(outer.read(prefix+'executed_script.py'))!=submission['worker_sha256']:
            raise ValueError('Actual completed endpoint execution differs')
        if not backend['accepted'] or backend['binary_sha256']!='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2' or b'GPU_KERNEL_EXECUTED' not in outer.read(prefix+'GPU_kernel_proof.txt'):raise ValueError('Actual GPU backend/kernel proof differs')
        results=json.loads(outer.read(prefix+'result.json'))['results']
        for label,audit_path in [('initial',args.initial_audit),('final',args.final_audit)]:
            audited=json.loads(audit_path.read_bytes());row=next(v for v in results if v['endpoint']==label);raw=outer.read(prefix+label+'_raw.zip')
            if not audited['endpoint_accepted'] or audited['max_force_eV_A']>.0005 or audited['charge_e']!=-1 or audited['NELECT']!=268 or sha(raw)!=audited['raw_archive_sha256']:raise ValueError('Actual independently audited tight endpoint differs')
            leaf=output/label;leaf.mkdir()
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                if any(Path(n).name in {'POTCAR','CHG','CHGCAR','WAVECAR','WAVEDER'} or '..' in Path(n).parts for n in z.namelist()):raise ValueError('Unexpected source public payload')
                for name in ['INCAR','KPOINTS','POSCAR','CONTCAR','vasprun.xml','OUTCAR','vasp.stdout']:(leaf/name).write_bytes(z.read(name))
                xml=z.read('vasprun.xml');require_same_paw(xml,audited['actual_XML_PAW_signature']);require_normal_gpu_termination(z.read('OUTCAR'),z.read('vasp.stdout'))
            q=charge_and_result(leaf);tree=ET.fromstring(xml)
            def parameter(key):return tree.find("parameters//i[@name='"+key+"']").text.strip()
            for key,value in [('IBRION',2),('ISIF',2),('ISYM',0),('ISPIN',1),('NSW',300),('NELM',240)]:
                if int(parameter(key))!=value:raise ValueError('Actual tight endpoint branch differs')
            precision=require_actual_ediff((leaf/'OUTCAR').read_bytes(),1e-9,parameter('EDIFF'))
            if float(parameter('ENMAX'))!=1050 or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=[3,3,3]:raise ValueError('Actual tight endpoint cut/k differs')
            if any(not 0<len(c.findall('scstep'))<240 for c in tree.findall('calculation')):raise ValueError('Actual endpoint SCF not converged')
            current=read(leaf/'vasprun.xml',format='vasp-xml');cont=read(leaf/'CONTCAR',format='vasp');_,distance=find_mic(current.positions-cont.positions,current.cell,pbc=True)
            force=float(np.linalg.norm(q['forces_eV_A'],axis=1).max())
            if len(current)!=53 or q['charge_e']!=-1 or q['NELECT']!=268 or force>.0005 or abs(force-audited['max_force_eV_A'])>1e-10 or abs(q['energy_eV']-audited['energy_eV'])>1e-10 or max(distance)>1e-6 or not np.allclose(current.cell.array,cont.cell.array,atol=1e-7,rtol=0) or current.get_chemical_symbols()!=cont.get_chemical_symbols():raise ValueError('Actual endpoint force/quantum geometry differs')
            if sha(xml)!=row['XML_sha256'] or sha((leaf/'CONTCAR').read_bytes())!=row['CONTCAR_sha256'] or audited['XML_sha256']!=row['XML_sha256']:raise ValueError('Actual endpoint raw/output fingerprint differs')
            activity=gpu_activity(json.loads(outer.read(prefix+label+'_GPU_use.json')),provenance['GPU_UUID'])
            atoms.append(current);rows[label]=dict(endpoint_accepted=True,XML_sha256=sha(xml),CONTCAR_sha256=row['CONTCAR_sha256'],max_force_eV_A=force,
                actual_vacancy=audited['actual_vacancy_audit'],source_audit=audit_path.resolve().relative_to(ROOT).as_posix(),source_audit_sha256=sha(audit_path.read_bytes()),actual_GPU_activity=activity,runtime_EDIFF_evidence=precision)
    if atoms[0].get_chemical_symbols()!=atoms[1].get_chemical_symbols() or not np.allclose(atoms[0].cell.array,atoms[1].cell.array,atol=1e-7,rtol=0):raise ValueError('Paired endpoint physical identities differ')
    delta=float(atoms[1].get_potential_energy()-atoms[0].get_potential_energy())
    if abs(delta)>.0005:raise ValueError('Equivalent endpoint energies differ by over0.5meV')
    (output/'source_closed_path.traj').write_bytes(trajectory);images=read(output/'source_closed_path.traj',index='-7:');displacements=[]
    if len(images)!=7:raise ValueError('Source path must have7 actual images')
    for image in images:
        if image.get_chemical_symbols()!=atoms[0].get_chemical_symbols() or not np.allclose(image.cell.array,atoms[0].cell.array,atol=1e-7,rtol=0) or image.constraints:raise ValueError('Old actual path changed physical model')
    for i,a in [(0,atoms[0]),(6,atoms[1])]:
        _,d=find_mic(images[i].positions-a.positions,a.cell,pbc=True);displacements.append(float(max(d)))
    if max(displacements)>.2:raise ValueError('Tight endpoints too far from the audited path seed')
    audit=dict(ready_for_pilot_NEB=True,metadata=meta,endpoints=rows,signed_final_minus_initial_eV=delta,
               endpoint_equality_tolerance_eV=.0005,endpoint_force_limit_eV_A=.0005,quantum_geometry_identity_verified=True,
               source_old_closed_path_sha256=sha(trajectory),tight_endpoint_max_displacements_from_old_path_A=displacements,
               old_energies_and_forces_reused=False,full_Hessian_verified=False,production_transport_admitted=False)
    (output/'audit.json').write_text(json.dumps(audit,indent=2))
    for name in ['queue_dedicated_seeded_pair_NEB_v1.py','queue_dedicated_DFT_parity.py']:(output/name).write_bytes((ROOT/'scripts'/name).read_bytes())
    manifest=dict(case='LiF_tight_seeded_VLi_minus1',metadata=meta,source_pending_hold_required=False,PAW_sha256=provenance['PAW_sha256'],
                  intermediate_images=5,EDIFF_eV=1e-9,climb_force_limit_eV_A=.01,required_GPU_binary_sha256=backend['binary_sha256'],
                  scientific_scope='New tight-endpoint53atom charged-vacancy NEB seeded only by actual prior path coordinates; all intermediate forces/energies reevaluated. No barrier, minima-Hessian, size/network or conductivity admission.',
                  files={p.relative_to(output).as_posix():sha(p.read_bytes()) for p in output.rglob('*') if p.is_file()})
    (output/'manifest.json').write_text(json.dumps(manifest,indent=2))
    print(json.dumps(dict(package=output.relative_to(ROOT).as_posix(),manifest_sha256=sha((output/'manifest.json').read_bytes()),endpoint_energy_difference_eV=delta,endpoint_max_forces_eV_A=[v['max_force_eV_A'] for v in rows.values()],endpoint_seed_displacements_A=displacements,submitted=False)))

if __name__=='__main__':main()
