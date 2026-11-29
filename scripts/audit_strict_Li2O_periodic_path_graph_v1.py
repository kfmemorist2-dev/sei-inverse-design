"""Geometric winding and lifted graph for the actual new strict-parent oxide.

No symmetry-expanded quantum energies or kinetic rates are assigned. Pristine
space-group operations, rather than translations alone, map the Li sublattice.
"""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from pymatgen.core import Structure
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from scipy.optimize import linear_sum_assignment
from audit_strict_Li2O_source_binding import audit as source_binding
from audit_defect_path_symmetry import permutation_for,mesh_preserved,select_rotation_generators
from audit_vacancy_endpoints import identify_vacancy
from audit_LiF_actual_periodic_graph_v1 import destination
from periodic_path_geometry import continuous_atom_path
from build_Li_hop_networks import canonical,connectivity

ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    binding=source_binding()
    source=ROOT/'results/dedicated_NEB_raw_audits/20261107T132906Z/Li2O_strict_parent_NEB_P40_v1_20261107'
    audited=json.loads((source/'audit.json').read_bytes());trajectory=source/'climb.traj'
    if sha(trajectory)!=audited['source_climb_trajectory_sha256'] or audited['package_manifest_sha256']!=binding['package_manifest_sha256']:
        raise ValueError('Actual new-parent path source differs')
    inputs=ROOT/'deployment/Li2O_strict_parent_endpoints_v1';meta=audited['metadata']
    reference=Structure.from_file(inputs/'perfect_reference_POSCAR');images=read(trajectory,index='-7:')
    initial,final=[AseAtomsAdaptor.get_structure(a) for a in [images[0],images[-1]]]
    observed=[identify_vacancy(reference,s) for s in [initial,final]]
    origin=observed[0]['vacancy_site_in_pristine'];target=observed[1]['vacancy_site_in_pristine']
    if [origin,target]!=[meta['vacancy_site_in_perfect'],meta['final_vacancy_site_in_perfect']]:
        raise ValueError('Actual endpoint vacancy sites differ')
    moving=meta['moving_atom_after_removal'];continuous=continuous_atom_path(images,moving)
    ideal_initial=read(inputs/'initial/POSCAR',format='vasp');ideal_final=read(inputs/'final/POSCAR',format='vasp')
    ideal=ideal_final.positions[moving]-ideal_initial.positions[moving]
    correction_initial,_=find_mic(images[0].positions[moving]-ideal_initial.positions[moving],initial.lattice.matrix,pbc=True)
    correction_final,_=find_mic(images[-1].positions[moving]-ideal_final.positions[moving],initial.lattice.matrix,pbc=True)
    residual=float(np.linalg.norm(np.asarray(continuous['continuous_net_displacement_A'])-ideal-correction_final+correction_initial))
    if residual>1e-6:raise ValueError('Continuous winding differs from declared ideal branch and actual endpoint relaxation')
    sites=[i for i,s in enumerate(reference) if s.specie.symbol=='Li'];vacancy_vector=-ideal
    j,image,distance=destination(reference,sites,origin,vacancy_vector)
    if j!=target:raise ValueError('Declared vacancy branch reaches another site')
    # Record the actual initial little group without attaching energies to it.
    operators=[];sweep=[];center=reference[origin].frac_coords+reference.lattice.get_fractional_coords(observed[0]['framework_translation_A'])
    for tolerance in [1e-5,1e-4,1e-3]:
        analyzer=SpacegroupAnalyzer(initial,symprec=tolerance)
        sweep.append(dict(symprec_A=tolerance,spacegroup=analyzer.get_space_group_symbol(),operators=len(analyzer.get_symmetry_operations())))
    for op in SpacegroupAnalyzer(initial,symprec=1e-5).get_symmetry_operations():
        permutation,error=permutation_for(initial,op,1e-5)
        fixed=reference.lattice.get_distance_and_image(op.operate(center),center)[0]
        if fixed>2e-5:raise ValueError('Actual little-group operation moves the vacancy')
        if mesh_preserved(op.rotation_matrix,meta['kmesh']):
            operators.append(dict(fractional_rotation=op.rotation_matrix.tolist(),fractional_translation=op.translation_vector.tolist(),site_permutation=permutation,max_initial_site_mapping_residual_A=error))
    generators,order=select_rotation_generators(operators)
    # Apply only genuine pristine species-preserving operations. Li sites need
    # not all be related by pure translation (unlike the fluoride example).
    edges=set();bulk_ops=0;endpoint_matches=[]
    for op in SpacegroupAnalyzer(reference,symprec=1e-6).get_symmetry_operations():
        if not mesh_preserved(op.rotation_matrix,meta['kmesh']):continue
        permutation,error=permutation_for(reference,op,1e-6);i=permutation[origin]
        vector=reference.lattice.get_cartesian_coords(op.rotation_matrix@reference.lattice.get_fractional_coords(vacancy_vector))
        j,n,error=destination(reference,sites,i,vector);edges.add(canonical(i,j,n));bulk_ops+=1
        if i==target:
            transformed=op.operate_multi(initial.frac_coords);maximum=0.
            for species in sorted({s.species_string for s in initial}):
                indices=[k for k,s in enumerate(initial) if s.species_string==species]
                distances=reference.lattice.get_all_distances(transformed[indices],final.frac_coords[indices]);r,c=linear_sum_assignment(distances)
                maximum=max(maximum,float(distances[r,c].max()))
            endpoint_matches.append(maximum)
    if not edges or not endpoint_matches:raise ValueError('No pristine path orbit or endpoint geometric equivalence candidate')
    graph=connectivity(sites,sorted(edges));rows=[]
    for i,j,n in sorted(edges):
        vector=(reference[j].frac_coords+np.array(n)-reference[i].frac_coords)@reference.lattice.matrix
        rows.append(dict(source_vacancy_site=i,target_vacancy_site=j,image=list(n),vacancy_displacement_A=vector.tolist(),hop_length_A=float(np.linalg.norm(vector))))
    out=ROOT/'results/strict_Li2O_periodic_path_graph'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ');out.mkdir(parents=True,exist_ok=False)
    report=dict(phase='Li2O',scope='Geometric orbit of the new strict-parent actual vacancy branch, not a kinetic network',
        source_actual_NEB_audit=(source/'audit.json').relative_to(ROOT).as_posix(),source_actual_NEB_audit_sha256=sha(source/'audit.json'),
        source_actual_trajectory_sha256=sha(trajectory),parent_CONTCAR_sha256=meta['parent_CONTCAR_sha256'],
        perfect_reference_sha256=sha(inputs/'perfect_reference_POSCAR'),source_binding=binding,
        actual_endpoint_vacancy_audits=observed,continuous_actual_moving_atom_path=continuous,
        actual_continuous_branch_after_endpoint_relaxation_residual_A=residual,ideal_ion_hop_A=ideal.tolist(),ideal_vacancy_hop_A=vacancy_vector.tolist(),
        source_vacancy_target_site=target,source_vacancy_image=list(image),source_destination_residual_A=distance,
        actual_initial_symmetry_tolerance_sweep=sweep,mesh_preserving_actual_initial_operators=operators,
        actual_initial_rotation_generators=generators,actual_initial_rotation_group_order=order,
        pristine_mesh_preserving_operators=bulk_ops,pristine_Li_sites=len(sites),geometric_edges=rows,undirected_periodic_edges=len(rows),
        best_actual_final_vs_spacegroup_transformed_initial_residual_A=min(endpoint_matches),
        endpoint_equivalence_geometric_test_tolerance_A=.001,endpoint_geometric_equivalence_within_test_tolerance=min(endpoint_matches)<=.001,
        geometric_connectivity=graph,expanded_energies_or_barriers_assigned=False,new_DFT_calculations=0,
        rotated_energy_force_numerical_parity_verified=False,size_convergence=False,kinetic_network_verified=False,
        jump_prefactors_verified=False,equilibrium_carrier_population_verified=False,ionic_conductivity_S_cm=None,multiobjective_ranking_admitted=False,
        analyzer_sha256=sha(Path(__file__)),integer_graph_contract_sha256=sha(ROOT/'scripts/periodic_graph_contract.py'))
    (out/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    (out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=out.relative_to(ROOT).as_posix(),sites=len(sites),edges=len(rows),initial_point_group_order=order,
                         periodic_graph=graph,endpoint_geometric_residual_A=min(endpoint_matches),kinetic_network_verified=False)))


if __name__=='__main__':main()
