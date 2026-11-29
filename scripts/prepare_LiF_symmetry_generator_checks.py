"""Freeze four new scalar-PBE parity queries against existing raw references.

Existing fresh EDIFF1e-8 reference calls are reused by hash, not recomputed.
Predicted rotated forces are comparison targets, not independent DFT labels.
"""
from pathlib import Path
import io,json,hashlib,tempfile,zipfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from audit_frozen_barrier_outputs import Archive
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import paw_signature,require_normal_gpu_termination

ROOT=Path(__file__).resolve().parents[1]
def sha(data):return hashlib.sha256(data).hexdigest()


def main():
    registry=json.loads((ROOT/'config/job_registry.json').read_text(encoding='utf-8'))
    pointer=json.loads((ROOT/'results/defect_path_symmetry_latest_stdout.json').read_text());source=ROOT/pointer['output']/'analysis.json';report=json.loads(source.read_text())
    phase=next(r for r in report['phases'] if r['phase']=='LiF');requests=phase['geometry_only_generator_requests']
    if phase['generator_rotation_group_order']!=48 or len(requests)!=2 or not phase['generators_cover_initial_rotation_group']:raise ValueError('Two actual defect generators must cover the48-element initial rotation group')
    original=ROOT/'deployment/LiF_frozen_checks_v1';config=json.loads((original/'manifest.json').read_text());audit_path=ROOT/registry['LiF_frozen_cut_k_raw_audit'];audit=json.loads(audit_path.read_text())
    if not audit['frozen_geometry_energy_sensitivity_accepted'] or sha((original/'manifest.json').read_bytes())!=audit['source_package_manifest_sha256']:raise ValueError('Prior fresh-reference raw audit differs')
    if config['metadata']['source_trajectory_sha256']!=phase['source_trajectory_sha256']:raise ValueError('References belong to another path')
    candidates=[]
    for manifest in (ROOT/'results/dedicated_checkpoints').glob('*/manifest.json'):
        for row in json.loads(manifest.read_text())['checkpoints']:
            if row['sha256']==audit['source_checkpoint_sha256']:candidates.append((manifest,row))
    if len(candidates)!=1:raise ValueError('Unique original reference checkpoint required')
    manifest,record=candidates[0];archive=manifest.parent/record['local_file']
    if sha(archive.read_bytes())!=record['sha256']:raise ValueError('Reference checkpoint bytes changed')
    baseline={};reference_text={};outer=Archive(archive)
    try:
        provenance_name=next(n for n in outer.names if n.endswith('/provenance.json'));prefix=provenance_name[:-len('provenance.json')]
        executed=json.loads(outer.read(provenance_name))
        if executed['package']!=config or executed['PAW_sha256']!=audit['actual_PAW_sha256']:raise ValueError('Reference quantum contract differs')
        for label in ['initial','saddle']:
            raw=outer.read(prefix+'reference_'+label+'_raw.zip')
            with zipfile.ZipFile(io.BytesIO(raw)) as z,tempfile.TemporaryDirectory() as tmp:
                leaf=Path(tmp)
                for name in ['INCAR','KPOINTS','POSCAR','vasprun.xml']:(leaf/name).write_bytes(z.read(name))
                require_normal_gpu_termination(z.read('OUTCAR'),z.read('vasp.stdout'));q=charge_and_result(leaf)
                checked=next(x for x in audit['raw_quantum_checks'] if x['endpoint']=='reference_'+label)
                if sha((leaf/'vasprun.xml').read_bytes())!=checked['XML_sha256'] or q['NELECT']!=268 or q['charge_e']!=-1:raise ValueError('Actual fresh-reference state differs')
                atoms=read(leaf/'vasprun.xml',format='vasp-xml');initial=read(leaf/'POSCAR',format='vasp');_,distance=find_mic(atoms.positions-initial.positions,atoms.cell,pbc=True)
                if max(distance)>1e-6 or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Reference geometry moved')
                baseline[label]=dict(energy_eV=q['energy_eV'],forces_eV_A=q['forces_eV_A'].tolist(),cell_A=atoms.cell.array.tolist(),positions_A=atoms.positions.tolist(),symbols=atoms.get_chemical_symbols(),XML_sha256=checked['XML_sha256'],actual_XML_PAW_signature=paw_signature((leaf/'vasprun.xml').read_bytes()),raw_call_archive_sha256=sha(raw))
                reference_text[label]={name:(leaf/name).read_bytes() for name in ['INCAR','KPOINTS','POSCAR']}
    finally:outer.close()
    trajectory=ROOT/Path(phase['source_audit']).parent/'climb.traj'
    if sha(trajectory.read_bytes())!=phase['source_trajectory_sha256']:raise ValueError('Source NEB geometry identity differs')
    images=read(trajectory,index='-7:')
    for label,index in [('initial',0),('saddle',requests[0]['source_saddle_index'])]:
        ref=baseline[label];image=images[index]
        _,distance=find_mic(np.array(ref['positions_A'])-image.positions,image.cell,pbc=True)
        if ref['symbols']!=image.get_chemical_symbols() or not np.allclose(ref['cell_A'],image.cell.array,atol=1e-7,rtol=0) or max(distance)>1e-6:
            raise ValueError('Fresh actual reference geometry differs from the symmetry source path')
    out=ROOT/'deployment/LiF_symmetry_generator_checks_v1';out.mkdir(exist_ok=False)
    (out/'source_actual_defect_symmetry_audit.json').write_bytes(source.read_bytes())
    (out/'existing_fresh_reference.json').write_text(json.dumps(dict(source_checkpoint_manifest=manifest.relative_to(ROOT).as_posix(),source_checkpoint=record,source_frozen_raw_audit=audit_path.relative_to(ROOT).as_posix(),source_frozen_raw_audit_sha256=sha(audit_path.read_bytes()),references=baseline),indent=2),encoding='utf-8')
    records=[]
    for number,request in enumerate(requests):
        operator=request['operator'];cell=np.array(baseline['initial']['cell_A']);rotation=cell.T@np.array(operator['fractional_rotation'])@np.linalg.inv(cell.T)
        for label in ['initial','saddle']:
            endpoint='generator'+str(number)+'_'+label;leaf=out/endpoint;leaf.mkdir();path=ROOT/request['folder']/(label+'_POSCAR')
            if sha(path.read_bytes())!=request['files'][path.name]:raise ValueError('Rotated geometry source changed')
            (leaf/'POSCAR').write_bytes(path.read_bytes())
            for name in ['INCAR','KPOINTS']:(leaf/name).write_bytes(reference_text[label][name])
            forces=np.array(baseline[label]['forces_eV_A'])@rotation.T;expected=np.empty_like(forces)
            for i,j in enumerate(operator['site_permutation']):expected[j]=forces[i]
            records.append(dict(endpoint=endpoint,folder=endpoint,NELECT=268,generator_index=number,geometry=label,
                                expected_energy_from_existing_reference_eV=baseline[label]['energy_eV'],
                                analytically_rotated_expected_force_eV_A=expected.tolist(),expected_values_are_comparison_targets_not_new_DFT_labels=True,
                                actual_operator=operator))
    metadata=dict(case=out.name,phase='LiF',atoms=53,charge_e=-1,NELECT=268,expected_paw_valence={'Li':3,'F':7},
                  ENCUT_eV=1050,kmesh=[3,3,3],source_trajectory_sha256=phase['source_trajectory_sha256'],source_symmetry_audit=source.relative_to(ROOT).as_posix(),source_symmetry_audit_sha256=sha(source.read_bytes()),
                  reference_checkpoint_sha256=record['sha256'],reference_EDIFF_eV=1e-8,query_EDIFF_eV=1e-8,
                  prospective_absolute_energy_difference_limit_eV=.001,prospective_maximum_force_component_difference_limit_eV_A=.0001,
                  full_initial_rotation_group_order=48,rotation_generators=2,complete_kinetic_network=False,ionic_conductivity_S_cm=None,
                  scope='Four independent rotated initial/saddle force calls, using two generators. Existing same-geometry/same-EDIFF raw references reused. No uncomputed symmetry-expanded DFT labels or conductivity')
    package=dict(metadata=metadata,records=records,calculation_kind='static_path_convergence',PAW_source_kind=config['PAW_source_kind'],private_PAW_source=config['private_PAW_source'],expected_PAW_sha256=audit['actual_PAW_sha256'],production_transport_admitted=False,
                 files={p.relative_to(out).as_posix():sha(p.read_bytes()) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(package,indent=2),encoding='utf-8')
    print(json.dumps(dict(package=out.name,manifest_sha256=sha((out/'manifest.json').read_bytes()),new_SCF_calls=4,existing_reference_calls_reused=2,submitted=False)))


if __name__=='__main__':main()
