"""Audit actual vacancy little groups; export unlabelled rotated SCF requests.

Cartesian direction span is deliberately not a periodic-network proof. No
transformed energies, forces, rates or conductivity labels are assigned.
"""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json
import numpy as np
from ase.io import read,write
from pymatgen.core import Structure
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from scipy.optimize import linear_sum_assignment
from audit_vacancy_endpoints import identify_vacancy

ROOT=Path(__file__).resolve().parents[1]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def mesh_preserved(rotation,mesh):
    rotation=np.asarray(rotation,float);mesh=np.asarray(mesh,float)
    action=np.diag(mesh)@np.linalg.inv(rotation).T@np.diag(1/mesh)
    return bool(np.allclose(action,np.rint(action),atol=1e-8,rtol=0) and abs(abs(np.linalg.det(rotation))-1)<1e-8)


def transform_chain(images,rotation,translation,permutation):
    cell=images[0].cell.array;inverse=np.linalg.inv(cell);initial=images[0].positions@inverse
    transformed_initial=initial@rotation.T+translation
    offsets=np.rint(initial[np.asarray(permutation)]-transformed_initial)
    transformed=[]
    for image in images:
        atoms=image.copy();atoms.calc=None
        for key in ['energy','free_energy','forces','stress']:
            atoms.info.pop(key,None)
            if key in atoms.arrays:del atoms.arrays[key]
        frac=image.positions@inverse@rotation.T+translation+offsets
        positions=np.empty_like(frac)
        for i,j in enumerate(permutation):positions[j]=frac[i]@cell
        atoms.positions=positions;transformed.append(atoms)
    return transformed


def permutation_for(structure,operation,tolerance):
    transformed=operation.operate_multi(structure.frac_coords);permutation=[None]*len(structure);maximum=0.
    for species in sorted({site.species_string for site in structure}):
        indices=[i for i,site in enumerate(structure) if site.species_string==species]
        distance=structure.lattice.get_all_distances(transformed[indices],structure.frac_coords[indices])
        rows,columns=linear_sum_assignment(distance)
        for i,j in zip(rows,columns):permutation[indices[i]]=indices[j];maximum=max(maximum,float(distance[i,j]))
    if maximum>tolerance or len(set(permutation))!=len(structure):raise ValueError('Actual defect symmetry does not preserve species/site geometry')
    return permutation,maximum


def rotation_group(generators):
    identity=np.eye(3,dtype=int);members={tuple(identity.ravel()):identity};pending=[identity]
    for current in pending:
        for generator in generators:
            target=np.asarray(generator,dtype=int)@current;key=tuple(target.ravel())
            if key not in members:
                if len(members)>=128:raise ValueError('Rotation group did not close within128 operations')
                members[key]=target;pending.append(target)
    return set(members)


def select_rotation_generators(operators):
    target={tuple(np.rint(op['fractional_rotation']).astype(int).ravel()) for op in operators}
    if len(target)!=len(operators):raise ValueError('Nontrivial translational subgroup requires a separate generator audit')
    selected=[];covered=rotation_group([])
    while covered!=target:
        best=None;best_group=covered
        for op in operators:
            candidate=rotation_group([np.rint(x['fractional_rotation']).astype(int) for x in selected+[op]])
            if not candidate<=target:raise ValueError('Actual initial rotations are not a closed group')
            if len(candidate)>len(best_group):best=op;best_group=candidate
        if best is None:raise ValueError('Could not generate the actual initial point group')
        selected.append(best);covered=best_group
    return selected,len(covered)


def main():
    out=ROOT/'results/defect_path_symmetry_audits'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ');out.mkdir(parents=True,exist_ok=False);records=[]
    configurations=[('LiF','results/LiF_NEB_GPU_194815','campaigns/transport_endpoints_v2/LiF_VLi_minus1'),
                    ('Li2O','results/dedicated_NEB_raw_audits/20261105T231722Z/Li2O_charged_NEB_P40_v1_20261105','deployment/Li2O_2x2x2_charged_endpoints_v1')]
    for phase,raw,inputs in configurations:
        source=ROOT/raw;folder=ROOT/inputs;audit=json.loads((source/'audit.json').read_text());meta=json.loads((folder/'metadata.json').read_text());trajectory=source/'climb.traj'
        if sha(trajectory)!=audit['source_climb_trajectory_sha256']:raise ValueError('Audited path trajectory changed')
        images=read(trajectory,index='-7:');initial=AseAtomsAdaptor.get_structure(images[0]);perfect=Structure.from_file(folder/'perfect_reference_POSCAR')
        if len(images)!=7 or len(initial)!=meta['atoms'] or audit.get('charge_e',audit.get('metadata',{}).get('charge_e'))!=-1:raise ValueError('Wrong path/model state')
        vacancy=identify_vacancy(perfect,initial)
        if vacancy['vacancy_site_in_pristine']!=meta['vacancy_site_in_perfect']:raise ValueError('Initial actual vacancy differs')
        moving=meta['moving_atom_after_removal'];vector=images[-1].positions[moving]-images[0].positions[moving]
        pristine_initial=read(folder/'initial/POSCAR',format='vasp');pristine_final=read(folder/'final/POSCAR',format='vasp')
        pristine_vector=pristine_final.positions[moving]-pristine_initial.positions[moving]
        sweep=[]
        for tolerance in [1e-5,1e-4,1e-3]:
            analyzer=SpacegroupAnalyzer(initial,symprec=tolerance)
            sweep.append(dict(symprec_A=tolerance,spacegroup=analyzer.get_space_group_symbol(),operations=len(analyzer.get_symmetry_operations())))
        tolerance=1e-5;analyzer=SpacegroupAnalyzer(initial,symprec=tolerance);operators=[];directions=[];pristine_directions=[]
        vacancy_center=perfect[meta['vacancy_site_in_perfect']].frac_coords+perfect.lattice.get_fractional_coords(vacancy['framework_translation_A'])
        for operation in analyzer.get_symmetry_operations(cartesian=False):
            permutation,residual=permutation_for(initial,operation,tolerance)
            fixed=initial.lattice.get_distance_and_image(operation.operate(vacancy_center),vacancy_center)[0]
            if fixed>2*tolerance:raise ValueError('Operator moves the unique vacancy center')
            rotation=np.asarray(operation.rotation_matrix);translation=np.asarray(operation.translation_vector)
            if not mesh_preserved(rotation,meta['kmesh']):continue
            fractional=initial.lattice.get_fractional_coords(vector);rotated=initial.lattice.get_cartesian_coords(rotation@fractional)
            rotated_pristine=initial.lattice.get_cartesian_coords(rotation@initial.lattice.get_fractional_coords(pristine_vector))
            chain=transform_chain(images,rotation,translation,permutation);target=permutation[moving]
            if np.linalg.norm((chain[-1].positions[target]-chain[0].positions[target])-rotated)>1e-7:raise ValueError('Unwrapped transformed winding changed')
            operators.append(dict(fractional_rotation=rotation.tolist(),fractional_translation=translation.tolist(),site_permutation=permutation,
                                  max_initial_site_mapping_residual_A=residual,vacancy_center_mapping_residual_A=float(fixed),
                                  transformed_moving_atom=target,actual_transformed_unwrapped_Li_displacement_A=rotated.tolist(),pristine_transformed_ion_displacement_A=rotated_pristine.tolist()))
            if not any(np.linalg.norm(rotated-np.array(v))<1e-4 for v in directions):directions.append(rotated.tolist())
            if not any(np.linalg.norm(rotated_pristine-np.array(v))<1e-4 for v in pristine_directions):pristine_directions.append(rotated_pristine.tolist())
        if not operators:raise ValueError('No mesh-preserving actual defect symmetry')
        record=dict(phase=phase,source_audit=(source/'audit.json').relative_to(ROOT).as_posix(),source_audit_sha256=sha(source/'audit.json'),
                    source_trajectory_sha256=sha(trajectory),perfect_reference_sha256=sha(folder/'perfect_reference_POSCAR'),metadata_sha256=sha(folder/'metadata.json'),
                    atoms=len(initial),charge_e=-1,NELECT=meta['NELECT'],kmesh=meta['kmesh'],
                    symmetry_tolerance_sweep=sweep,strict_mapping_tolerance_A=tolerance,mesh_preserving_operators=operators,
                    unique_actual_direction_vectors_A=directions,Cartesian_direction_span_rank=int(np.linalg.matrix_rank(np.array(directions),tol=1e-4)),
                    pristine_direction_vectors_A=pristine_directions,actual_vector_count_is_not_hop_class_count=True,
                    periodic_cycle_translation_rank=None,kinetic_network_verified=False,rotated_DFT_energy_force_parity_verified=False,
                    transformed_barriers_assigned=False,FFT_rotation_parity_verified=False,ionic_conductivity_S_cm=None,
                    Li2O_new_strict_parent_applicable=False if phase=='Li2O' else None)
        # Only LiF uses the already consistent neutral elastic parent. The legacy
        # oxide baseline is being replaced by a separate live endpoint job.
        if phase=='LiF':
            generators,order=select_rotation_generators(operators);requests=[]
            saddle=int(np.argmax([image.get_potential_energy() for image in images]))
            for number,operator in enumerate(generators):
                chain=transform_chain(images,np.array(operator['fractional_rotation']),np.array(operator['fractional_translation']),operator['site_permutation'])
                leaf=out/('LiF_generator_'+str(number));leaf.mkdir();write(leaf/'chain.traj',chain)
                cartesian=initial.lattice.matrix.T@np.array(operator['fractional_rotation'])@np.linalg.inv(initial.lattice.matrix.T)
                references={}
                for index,label in [(0,'initial'),(saddle,'saddle')]:
                    write(leaf/(label+'_POSCAR'),chain[index],format='vasp',direct=True,sort=False)
                    original=images[index].get_forces()@cartesian.T;expected=np.empty_like(original)
                    for i,j in enumerate(operator['site_permutation']):expected[j]=original[i]
                    references[label]=dict(source_image_index=index,source_energy_reference_eV=float(images[index].get_potential_energy()),
                        analytically_rotated_source_force_reference_eV_A=expected.tolist(),independent_rotated_DFT_label=False)
                requests.append(dict(folder=leaf.relative_to(ROOT).as_posix(),operator=operator,source_saddle_index=saddle,
                    geometry_files_have_no_energy_force_labels=True,DFT_submitted=False,comparison_references_only=references,files={p.name:sha(p) for p in leaf.iterdir()}))
            record['geometry_only_generator_requests']=requests
            record['generator_rotation_group_order']=order
            record['generators_cover_initial_rotation_group']=True
        records.append(record)
    report=dict(scope='Actual defect geometry and Gamma-mesh-preserving operators; unlabelled prospective parity requests only',phases=records,new_quantum_calculations=0,kinetic_network_verified=False,analyzer_sha256=sha(Path(__file__)))
    (out/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');(out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=out.relative_to(ROOT).as_posix(),phases=[dict(phase=r['phase'],actual_defect_symmetry=r['symmetry_tolerance_sweep'][0],mesh_preserving_operators=len(r['mesh_preserving_operators']),direction_vectors=len(r['unique_actual_direction_vectors_A']),Cartesian_span_rank=r['Cartesian_direction_span_rank']) for r in records],DFT_submitted=False,kinetic_network_verified=False)))


if __name__=='__main__':main()
