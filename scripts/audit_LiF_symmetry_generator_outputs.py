"""Independent raw audit for four pending LiF point-group parity calls.

Reference-only mode verifies existing raw references; it cannot admit any
uncomputed transformed query, migration network, size limit or conductivity.
"""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,io,json,tempfile,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.io.vasp import Incar,Kpoints
from audit_frozen_barrier_outputs import Archive
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result
from recorded_input_encoding_contract import require_recorded_LF_input

ROOT=Path(__file__).resolve().parents[1]
def sha(data):return hashlib.sha256(data).hexdigest()


def compare_transformed(actual_energy,actual_forces,reference,operator,energy_limit,force_limit):
    cell=np.asarray(reference['cell_A']);r=np.asarray(operator['fractional_rotation']);permutation=operator['site_permutation']
    cartesian=cell.T@r@np.linalg.inv(cell.T);source=np.asarray(reference['forces_eV_A'],float);actual=np.asarray(actual_forces,float)
    if sorted(permutation)!=list(range(len(source))) or source.shape!=actual.shape or source.shape[1:]!=(3,):raise ValueError('Invalid force/permutation dimensions')
    if not np.allclose(cartesian.T@cartesian,np.eye(3),atol=1e-7,rtol=0):raise ValueError('Nonorthogonal point-group operator')
    if not np.isfinite(actual).all() or not np.isfinite(source).all() or not np.isfinite(actual_energy) or not np.isfinite(reference['energy_eV']):raise ValueError('Nonfinite force/energy')
    expected=np.empty_like(source)
    for i,j in enumerate(permutation):expected[j]=source[i]@cartesian.T
    delta_energy=float(actual_energy-reference['energy_eV']);maximum=float(abs(actual-expected).max())
    return dict(energy_difference_eV=delta_energy,max_force_component_difference_eV_A=maximum,
                RMS_force_component_difference_eV_A=float(np.sqrt(np.mean((actual-expected)**2))),
                absolute_energy_limit_eV=energy_limit,force_component_limit_eV_A=force_limit,
                actual_energy_force_parity_accepted=bool(abs(delta_energy)<=energy_limit and maximum<=force_limit))


def verify_query_geometry(atoms,reference,operator):
    cell=np.asarray(reference['cell_A']);permutation=operator['site_permutation'];frac=np.asarray(reference['positions_A'])@np.linalg.inv(cell)
    transformed=(frac@np.asarray(operator['fractional_rotation']).T+np.asarray(operator['fractional_translation']))@cell
    positions=np.empty_like(transformed);symbols=[None]*len(permutation)
    if sorted(permutation)!=list(range(len(frac))):raise ValueError('Invalid geometry permutation')
    for i,j in enumerate(permutation):positions[j]=transformed[i];symbols[j]=reference['symbols'][i]
    if atoms.get_chemical_symbols()!=symbols or not np.allclose(atoms.cell.array,cell,atol=1e-7,rtol=0):raise ValueError('Mapped cell or species differ from the actual reference')
    _,distance=find_mic(atoms.positions-positions,cell,pbc=True);maximum=float(max(distance))
    if maximum>1e-6:raise ValueError('Mapped query is not this reference/point-group transformation')
    return maximum


def gpu_activity(samples,uuid):
    active=[]
    for row in samples:
        fields=row.get('sample','').strip().split(',')
        if len(fields)!=4 or fields[0].strip()!=uuid:continue
        try:memory,utilization=float(fields[1]),float(fields[2])
        except ValueError:continue
        if np.isfinite(memory+utilization) and memory>256 and utilization>0:active.append((memory,utilization))
    if not active:raise ValueError('No actual VASP-time GPU memory/utilization evidence on the recorded UUID')
    return dict(GPU_UUID=uuid,active_samples=len(active),maximum_observed_memory_MiB=max(x[0] for x in active),maximum_observed_utilization_percent=max(x[1] for x in active))


def static_raw(raw_bytes,expected_folder,meta,paw):
    with zipfile.ZipFile(io.BytesIO(raw_bytes)) as raw,tempfile.TemporaryDirectory() as tmp:
        leaf=Path(tmp)
        for name in ['INCAR','KPOINTS','POSCAR','vasprun.xml']:(leaf/name).write_bytes(raw.read(name))
        for name in ['INCAR','KPOINTS','POSCAR']:
            expected=(expected_folder/name).read_bytes();actual=raw.read(name)
            if actual!=expected:
                require_recorded_LF_input(name,expected,actual,sha(expected),json.loads(raw.read('input_text_encoding.json')))
        outcar=raw.read('OUTCAR');require_normal_gpu_termination(outcar,raw.read('vasp.stdout'))
        if b'aborting loop because EDIFF is reached' not in outcar:raise ValueError('Explicit SCF convergence marker absent')
        xml=raw.read('vasprun.xml');require_same_paw(xml,paw);q=charge_and_result(leaf)
        tree=ET.fromstring(xml)
        def parameter(name):
            node=tree.find("parameters//i[@name='"+name+"']")
            if node is None:raise ValueError('Missing actual parameter '+name)
            return node.text.strip()
        if int(parameter('ISPIN'))!=1 or parameter('GGA').upper()!='PE':raise ValueError('Not scalar nonspin PBE')
        for name in ['LHFCALC','LSORBIT','LNONCOLLINEAR']:
            if parameter(name).upper() not in ['F','FALSE','.FALSE.']:raise ValueError('Changed actual Hamiltonian')
        if abs(float(parameter('EDIFF'))-1e-8)>1e-15:raise ValueError('Actual SCF tolerance changed')
        if any(not step.findall('scstep') for step in tree.findall('calculation')):raise ValueError('Empty electronic SCF history')
        incar=Incar.from_file(leaf/'INCAR');mesh=Kpoints.from_file(leaf/'KPOINTS')
        if incar['ENCUT']!=meta['ENCUT_eV'] or incar['IBRION']!=-1 or incar['NSW']!=0 or list(mesh.kpts[0])!=meta['kmesh'] or mesh.style.name!='Gamma' or any(mesh.kpts_shift):raise ValueError('Actual frozen workflow differs')
        if float(parameter('ENMAX'))!=meta['ENCUT_eV'] or list(map(int,tree.find("kpoints/generation/v[@name='divisions']").text.split()))!=meta['kmesh']:raise ValueError('Actual XML cut/k differs')
        atoms=read(leaf/'vasprun.xml',format='vasp-xml');initial=read(leaf/'POSCAR',format='vasp');_,distance=find_mic(atoms.positions-initial.positions,initial.cell,pbc=True)
        if atoms.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0) or max(distance)>1e-6:raise ValueError('Frozen force geometry moved')
        if len(atoms)!=meta['atoms'] or q['NELECT']!=meta['NELECT'] or q['charge_e']!=meta['charge_e'] or not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['stress_VASP_kbar']).all():raise ValueError('Actual quantum state/data differ')
        free=float(tree.findall('calculation')[-1].find("energy/i[@name='e_fr_energy']").text)
        if not np.isfinite(q['energy_eV']) or not np.isfinite(free) or abs(free-q['energy_eV'])/meta['atoms']>.0001:raise ValueError('Energy derivative semantics not admitted')
        return dict(energy_eV=q['energy_eV'],forces_eV_A=q['forces_eV_A'].tolist(),cell_A=atoms.cell.array.tolist(),positions_A=atoms.positions.tolist(),symbols=atoms.get_chemical_symbols(),
                    XML_sha256=sha(xml),actual_NELECT=q['NELECT'],actual_charge_e=q['charge_e'],actual_SCF_EDIFF_eV=1e-8,actual_PAW_signature=paw,
                    normal_termination=True,actual_GPU_runtime_verified=True,all_SCF_steps_verified=True)


def load_references(package,config):
    saved=json.loads((package/'existing_fresh_reference.json').read_text());manifest=ROOT/saved['source_checkpoint_manifest'];record=saved['source_checkpoint'];archive=manifest.parent/record['local_file']
    if sha(archive.read_bytes())!=record['sha256'] or record['sha256']!=config['metadata']['reference_checkpoint_sha256']:raise ValueError('Reference checkpoint identity differs')
    raw_audit=ROOT/saved['source_frozen_raw_audit']
    if sha(raw_audit.read_bytes())!=saved['source_frozen_raw_audit_sha256']:raise ValueError('Reference source audit changed')
    audit=json.loads(raw_audit.read_text());outer=Archive(archive);references={}
    try:
        name=next(n for n in outer.names if n.endswith('/provenance.json'));prefix=name[:-len('provenance.json')];provenance=json.loads(outer.read(name));old=provenance['package'];folder=ROOT/'deployment'/old['metadata']['case']
        if old!=json.loads((folder/'manifest.json').read_text()) or sha((folder/'manifest.json').read_bytes())!=audit['source_package_manifest_sha256']:raise ValueError('Reference package identity differs')
        if provenance['PAW_sha256']!=config['expected_PAW_sha256']:raise ValueError('Reference PAW bytes differ')
        for label in ['initial','saddle']:
            ref=saved['references'][label];raw=outer.read(prefix+'reference_'+label+'_raw.zip')
            if sha(raw)!=ref['raw_call_archive_sha256']:raise ValueError('Reference force-call archive changed')
            q=static_raw(raw,folder/('reference_'+label),config['metadata'],ref['actual_XML_PAW_signature'])
            q['actual_GPU_activity']=gpu_activity(json.loads(outer.read(prefix+'reference_'+label+'_GPU_use.json')),provenance['GPU_UUID'])
            if q['XML_sha256']!=ref['XML_sha256'] or abs(q['energy_eV']-ref['energy_eV'])>1e-12 or not np.allclose(q['forces_eV_A'],ref['forces_eV_A'],atol=1e-12,rtol=0):raise ValueError('Saved reference differs from actual XML')
            references[label]=q
    finally:outer.close()
    return references


def main():
    parser=argparse.ArgumentParser();group=parser.add_mutually_exclusive_group(required=True);group.add_argument('--reference-only',action='store_true');group.add_argument('--checkpoint-manifest',type=Path);args=parser.parse_args()
    package=ROOT/'deployment/LiF_symmetry_generator_checks_v1';manifest_path=package/'manifest.json';config=json.loads(manifest_path.read_text());meta=config['metadata']
    submission=json.loads((ROOT/'results/LiF_symmetry_generators_submission.json').read_text())
    if sha(manifest_path.read_bytes())!=submission['package_manifest_sha256'] or meta['prospective_absolute_energy_difference_limit_eV']!=.001 or meta['prospective_maximum_force_component_difference_limit_eV_A']!=.0001:raise ValueError('Submitted contract/targets changed')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen symmetry package changed')
    references=load_references(package,config);checks=[];source_checkpoint=None
    source=json.loads((package/'source_actual_defect_symmetry_audit.json').read_text());phase=next(row for row in source['phases'] if row['phase']=='LiF')
    trajectory=ROOT/Path(phase['source_audit']).parent/'climb.traj'
    if sha(trajectory.read_bytes())!=meta['source_trajectory_sha256'] or sha((ROOT/phase['source_audit']).read_bytes())!=phase['source_audit_sha256']:raise ValueError('Source NEB identity differs')
    images=read(trajectory,index='-7:')
    for label,index in [('initial',0),('saddle',phase['geometry_only_generator_requests'][0]['source_saddle_index'])]:
        ref=references[label];image=images[index];_,distance=find_mic(np.array(ref['positions_A'])-image.positions,image.cell,pbc=True)
        if ref['symbols']!=image.get_chemical_symbols() or not np.allclose(ref['cell_A'],image.cell.array,atol=1e-7,rtol=0) or max(distance)>1e-6:raise ValueError('Actual fresh reference does not belong to the source NEB')
    query_residuals={}
    for spec in config['records']:
        expected_operator=phase['geometry_only_generator_requests'][spec['generator_index']]['operator']
        if expected_operator!=spec['actual_operator']:raise ValueError('Query operator is not the audited generator')
        atoms=read(package/spec['folder']/'POSCAR',format='vasp')
        query_residuals[spec['endpoint']]=verify_query_geometry(atoms,references[spec['geometry']],spec['actual_operator'])
    if args.checkpoint_manifest:
        records=json.loads(args.checkpoint_manifest.read_text())['checkpoints'];record=next(r for r in records if r['job']=='LiF_symmetry_generators_P40_v1_20261107');archive=args.checkpoint_manifest.parent/record['local_file']
        if sha(archive.read_bytes())!=record['sha256']:raise ValueError('New checkpoint transfer differs')
        outer=Archive(archive);source_checkpoint=record
        try:
            name=next(n for n in outer.names if n.endswith('/provenance.json'));prefix=name[:-len('provenance.json')];provenance=json.loads(outer.read(name))
            if provenance['package']!=config or provenance['PAW_sha256']!=config['expected_PAW_sha256']:raise ValueError('Executed physical contract differs')
            result_name=prefix+'result.json' if prefix+'result.json' in outer.names else prefix+'partial_result.json';rows=json.loads(outer.read(result_name))['results'];seen=set()
            for row in rows:
                label=row['endpoint']
                if label in seen:raise ValueError('Duplicate quantum query')
                seen.add(label);spec=next(s for s in config['records'] if s['endpoint']==label);reference=references[spec['geometry']]
                q=static_raw(outer.read(prefix+label+'_raw.zip'),package/spec['folder'],meta,reference['actual_PAW_signature'])
                activity=gpu_activity(json.loads(outer.read(prefix+label+'_GPU_use.json')),provenance['GPU_UUID'])
                if q['XML_sha256']!=row['XML_sha256'] or abs(q['energy_eV']-row['energy_eV'])>1e-7 or not np.allclose(q['forces_eV_A'],row['forces_eV_A'],atol=1e-7,rtol=0):raise ValueError('Worker report differs from raw XML')
                comparison=compare_transformed(q['energy_eV'],q['forces_eV_A'],reference,spec['actual_operator'],meta['prospective_absolute_energy_difference_limit_eV'],meta['prospective_maximum_force_component_difference_limit_eV_A'])
                checks.append(dict(endpoint=label,actual_XML_sha256=q['XML_sha256'],actual_raw_state_and_GPU_verified=True,actual_GPU_activity=activity,actual_geometry_to_reference_transform_residual_A=query_residuals[label],**comparison))
        finally:outer.close()
    labels={row['endpoint'] for row in checks};missing=[row['endpoint'] for row in config['records'] if row['endpoint'] not in labels]
    accepted=not missing and all(row['actual_energy_force_parity_accepted'] for row in checks)
    report=dict(case=meta['case'],source_package_manifest_sha256=sha(manifest_path.read_bytes()),source_checkpoint=source_checkpoint,
                reference_only=args.reference_only,existing_reference_calls_raw_verified=2,new_rotated_calls_raw_audited=len(checks),checks=checks,missing_closed_calls=missing,
                actual_reference_GPU_activity={label:reference['actual_GPU_activity'] for label,reference in references.items()},
                all_input_geometries_bound_to_actual_reference_transform=True,input_geometry_transform_residuals_A=query_residuals,
                all_expected_calls_closed=not missing,point_group_generator_energy_force_parity_accepted=bool(accepted),
                new_reference_DFT_calculations=0,full_reoptimized_NEB_verified=False,size_convergence=False,complete_migration_network=False,ionic_conductivity_S_cm=None,
                training_admitted=False,multiobjective_ranking_admitted=False,analyzer_sha256=sha(Path(__file__).read_bytes()))
    output=ROOT/'results/symmetry_generator_raw_audits'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ');output.mkdir(parents=True,exist_ok=False)
    (output/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');(output/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=output.relative_to(ROOT).as_posix(),references_verified=2,rotated_calls_audited=len(checks),missing_closed_calls=missing,point_group_generator_parity_accepted=bool(accepted))))


if __name__=='__main__':main()
