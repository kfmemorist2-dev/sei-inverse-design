"""Prepare unsubmitted oxide little-group parity queries using actual references.

Numerical comparison targets are explicitly uncomputed transformed references.
No server submission occurs; all six source cut/k controls must pass first.
"""
from pathlib import Path
import hashlib,io,json,tempfile,zipfile
import numpy as np
from ase.io import read,write
from ase.geometry import find_mic
from audit_defect_path_symmetry import transform_chain,rotation_group
from neb_raw_identity_contract import require_normal_gpu_termination,paw_signature
from queue_dedicated_DFT_parity import charge_and_result
from normalize_VASP_text_inputs import normalize_vasp_text_inputs
ROOT=Path(__file__).resolve().parents[1]
def sha(data):return hashlib.sha256(data).hexdigest()


def main():
    registry=json.loads((ROOT/'config/job_registry.json').read_text(encoding='utf-8'))
    graph_path=ROOT/registry['Li2O_strict_parent_actual_periodic_graph_audit'];graph=json.loads(graph_path.read_bytes())
    generators=graph['actual_initial_rotation_generators']
    covered=rotation_group([np.rint(r['fractional_rotation']).astype(int) for r in generators])
    if len(generators)!=2 or len(covered)!=24 or graph['actual_initial_rotation_group_order']!=24:raise ValueError('Two generators must cover the actual24-operation little group')
    audit_path=ROOT/registry['Li2O_strict_parent_partial_frozen_raw_audit'];audit=json.loads(audit_path.read_bytes())
    source=ROOT/'deployment/Li2O_strict_parent_frozen_checks_v2';config=json.loads((source/'manifest.json').read_bytes())
    if sha((source/'manifest.json').read_bytes())!=audit['source_package_manifest_sha256'] or config['metadata']['source_trajectory_sha256']!=graph['source_actual_trajectory_sha256']:
        raise ValueError('Reference path and frozen package differ')
    candidates=[]
    for path in (ROOT/'results/dedicated_checkpoints').glob('*/manifest.json'):
        for entry in json.loads(path.read_bytes())['checkpoints']:
            if entry['sha256']==audit['source_checkpoint_sha256']:candidates.append((path,entry))
    if not candidates:raise ValueError('Retained actual reference checkpoint required')
    # Multiple identical retained snapshots carry identical scientific bytes.
    manifest,entry=sorted(candidates,key=lambda pair:str(pair[0]))[0];archive=manifest.parent/entry['local_file']
    if archive.stat().st_size!=entry['bytes'] or sha(archive.read_bytes())!=entry['sha256']:raise ValueError('Reference archive transfer identity differs')
    baseline={};texts={};prefix='queue/'+entry['job']+'/'
    with zipfile.ZipFile(archive) as outer:
        provenance=json.loads(outer.read(prefix+'provenance.json'))
        if provenance['package']!=config or provenance['PAW_sha256']!=config['expected_PAW_sha256']:raise ValueError('Reference execution contract differs')
        for label in ['initial','saddle']:
            raw_bytes=outer.read(prefix+'reference_'+label+'_raw.zip')
            with zipfile.ZipFile(io.BytesIO(raw_bytes)) as raw,tempfile.TemporaryDirectory() as tmp:
                leaf=Path(tmp)
                for name in ['INCAR','KPOINTS','POSCAR','vasprun.xml']:(leaf/name).write_bytes(raw.read(name))
                checked=next(r for r in audit['raw_quantum_checks'] if r['endpoint']=='reference_'+label)
                if sha(raw.read('vasprun.xml'))!=checked['XML_sha256']:raise ValueError('Actual audited reference XML differs')
                for name in ['INCAR','KPOINTS','POSCAR']:
                    if sha(raw.read(name))!=config['files']['reference_'+label+'/'+name]:raise ValueError('Actual reference input differs')
                require_normal_gpu_termination(raw.read('OUTCAR'),raw.read('vasp.stdout'));q=charge_and_result(leaf)
                if q['charge_e']!=-1 or q['NELECT']!=94:raise ValueError('Wrong actual oxide reference charge')
                atoms=read(leaf/'vasprun.xml',format='vasp-xml')
                baseline[label]=dict(energy_eV=q['energy_eV'],forces_eV_A=q['forces_eV_A'].tolist(),cell_A=atoms.cell.array.tolist(),positions_A=atoms.positions.tolist(),symbols=atoms.get_chemical_symbols(),XML_sha256=checked['XML_sha256'],actual_XML_PAW_signature=paw_signature(raw.read('vasprun.xml')),raw_call_archive_sha256=sha(raw_bytes))
                texts[label]={name:raw.read(name) for name in ['INCAR','KPOINTS']}
    trajectory=(ROOT/graph['source_actual_NEB_audit']).parent/'climb.traj'
    if sha(trajectory.read_bytes())!=graph['source_actual_trajectory_sha256']:raise ValueError('Actual source trajectory differs')
    images=read(trajectory,index='-7:');saddle=int(np.argmax([a.get_potential_energy() for a in images]))
    for label,index in [('initial',0),('saddle',saddle)]:
        ref=baseline[label];actual=images[index]
        _,distance=find_mic(np.array(ref['positions_A'])-actual.positions,actual.cell,pbc=True)
        if ref['symbols']!=actual.get_chemical_symbols() or not np.allclose(ref['cell_A'],actual.cell.array,atol=1e-7,rtol=0) or max(distance)>1e-6:raise ValueError('Actual reference geometry differs from path')
    out=ROOT/'deployment/Li2O_strict_parent_generator_checks_v1';out.mkdir(exist_ok=False)
    (out/'source_actual_periodic_graph.json').write_bytes(graph_path.read_bytes())
    (out/'existing_fresh_reference.json').write_text(json.dumps(dict(source_checkpoint_manifest=manifest.relative_to(ROOT).as_posix(),source_checkpoint=entry,source_raw_audit=audit_path.relative_to(ROOT).as_posix(),source_raw_audit_sha256=sha(audit_path.read_bytes()),references=baseline),indent=2),encoding='utf-8')
    records=[]
    for number,op in enumerate(generators):
        rotation=np.asarray(op['fractional_rotation']);translation=np.asarray(op['fractional_translation']);permutation=op['site_permutation']
        chain=transform_chain(images,rotation,translation,permutation);cell=images[0].cell.array;cartesian=cell.T@rotation@np.linalg.inv(cell.T)
        if not np.allclose(cartesian.T@cartesian,np.eye(3),atol=1e-7,rtol=0):raise ValueError('Nonorthogonal actual point-group operator')
        for label,index in [('initial',0),('saddle',saddle)]:
            endpoint=f'generator{number}_{label}';leaf=out/endpoint;leaf.mkdir();write(leaf/'POSCAR',chain[index],format='vasp',direct=True,sort=False)
            for name,data in texts[label].items():(leaf/name).write_bytes(data)
            normalize_vasp_text_inputs(leaf)
            rotated=np.asarray(baseline[label]['forces_eV_A'])@cartesian.T;expected=np.empty_like(rotated)
            for i,j in enumerate(permutation):expected[j]=rotated[i]
            records.append(dict(endpoint=endpoint,folder=endpoint,NELECT=94,generator_index=number,geometry=label,source_image_index=index,actual_operator=op,
                expected_energy_from_existing_reference_eV=baseline[label]['energy_eV'],analytically_rotated_expected_force_eV_A=expected.tolist(),expected_values_are_comparison_targets_not_new_DFT_labels=True))
    meta=dict(case=out.name,phase='Li2O',atoms=23,charge_e=-1,NELECT=94,expected_paw_valence={'Li':3,'O':6},ENCUT_eV=1150,kmesh=[4,4,4],
        source_trajectory_sha256=graph['source_actual_trajectory_sha256'],source_symmetry_audit=graph_path.relative_to(ROOT).as_posix(),source_symmetry_audit_sha256=sha(graph_path.read_bytes()),
        prospective_absolute_energy_difference_limit_eV=.001,prospective_maximum_force_component_difference_limit_eV_A=.0001,reference_EDIFF_eV=1e-8,query_EDIFF_eV=1e-8,
        full_initial_rotation_group_order=24,rotation_generators=2,source_cut_k_controls_required_before_submission=True,
        required_source_cut_k_package_manifest_sha256=audit['source_package_manifest_sha256'],full_pristine_spacegroup_parity_verified=False,
        scope='Prepared initial little-group parity only; no symmetry-expanded labels, full spacegroup equivalence, full path rates or conductivity',ionic_conductivity_S_cm=None)
    package=dict(metadata=meta,records=records,calculation_kind='static_path_convergence',PAW_source_kind=config['PAW_source_kind'],private_PAW_components=config['private_PAW_components'],expected_PAW_sha256=config['expected_PAW_sha256'],production_transport_admitted=False,files={p.relative_to(out).as_posix():sha(p.read_bytes()) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(package,indent=2),encoding='utf-8')
    print(json.dumps(dict(package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha((out/'manifest.json').read_bytes()),new_SCF_requests=4,existing_actual_references_reused=2,submitted=False,source_controls_must_pass_before_submission=True)))


if __name__=='__main__':main()
