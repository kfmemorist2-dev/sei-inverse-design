"""Identify the actual closed path branch; do not silently preserve a guessed MIC sign."""
from pathlib import Path
import hashlib,json
import numpy as np
from ase.io import read
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'results/dedicated_NEB_raw_audits/20261106T144244Z/Li3N_direct_vertical_NEB_P40_v1_20261105'
    audit=json.loads((source/'audit.json').read_text());trajectory=source/'climb.traj'
    if hashlib.sha256(trajectory.read_bytes()).hexdigest()!=audit['source_climb_trajectory_sha256'] or not audit['full_pilot_force_gate_accepted']:
        raise ValueError('Closed independently audited path required')
    images=read(trajectory,index='-7:');meta=audit['metadata'];moving=meta['moving_atom_after_removal'];cell=images[0].cell.array
    declared=np.asarray(meta['moving_displacement_A']);observed=images[-1].positions[moving]-images[0].positions[moving]
    offset=(observed-declared)@np.linalg.inv(cell);integer=np.rint(offset).astype(int)
    residual=float(np.linalg.norm((offset-integer)@cell))
    if residual>.001:raise ValueError('Observed endpoint is not the declared periodic-site pair')
    unit=observed/np.linalg.norm(observed)
    path=np.asarray([image.positions[moving]-images[0].positions[moving] for image in images])
    progress=path@unit;transverse=path-np.outer(progress,unit)
    if np.any(np.diff(progress)<-1e-5) or np.linalg.norm(transverse,axis=1).max()>.02:
        raise ValueError('Not the observed monotone axial moving-ion path')
    perfect_path=ROOT/'deployment/Li3N_direct_basal_vertical_v1/perfect_reference_POSCAR'
    original=json.loads((perfect_path.parent/'manifest.json').read_text())
    if hashlib.sha256(perfect_path.read_bytes()).hexdigest()!=original['files']['perfect_reference_POSCAR'] or original['metadata']!=meta:
        raise ValueError('Actual pristine reference/source metadata binding differs')
    perfect=Structure.from_file(perfect_path)
    if not np.allclose(perfect.lattice.matrix,cell,atol=1e-7,rtol=0) or perfect[meta['vacancy_site_in_perfect']].specie.symbol!='Li':
        raise ValueError('Pristine reference cell or vacancy species differs')
    vacancy=perfect[meta['vacancy_site_in_perfect']].frac_coords
    structure=Structure(cell,images[0].get_chemical_symbols(),images[0].positions,coords_are_cartesian=True)
    analyzer=SpacegroupAnalyzer(structure,symprec=.001);operations=[];fractional=declared@np.linalg.inv(cell)
    for op in analyzer.get_symmetry_operations(cartesian=False):
        shift=op.operate(vacancy)-vacancy
        if np.linalg.norm((shift-np.rint(shift))@cell)<.001 and np.linalg.norm((op.rotation_matrix@fractional)@cell+declared)<.001:
            operations.append(dict(rotation=op.rotation_matrix.tolist(),translation=op.translation_vector.tolist()))
    if not operations or np.linalg.norm(observed+declared)>.001:
        raise ValueError('Reversed half-cell branch not resolved by actual initial-defect symmetry')
    report=dict(source_raw_audit=str((source/'audit.json').relative_to(ROOT)),source_raw_audit_sha256=hashlib.sha256((source/'audit.json').read_bytes()).hexdigest(),
                source_trajectory_sha256=audit['source_climb_trajectory_sha256'],perfect_reference_sha256=hashlib.sha256(perfect_path.read_bytes()).hexdigest(),
                declared_Li_displacement_A=declared.tolist(),actual_unwrapped_Li_displacement_A=observed.tolist(),
                actual_branch_relative_lattice_offset=integer.tolist(),periodic_equivalence_residual_A=residual,
                source_unwrapped_direction_preserved=False,actual_moving_ion_path_monotone_axial=True,
                projected_progress_A=progress.tolist(),maximum_transverse_displacement_A=float(np.linalg.norm(transverse,axis=1).max()),
                initial_defect_spacegroup=analyzer.get_space_group_symbol(),symprec_A=.001,
                vacancy_fixed_axis_reversing_symmetry_operations=operations,geometric_sign_equivalence_checked=True,
                independently_computed_positive_c_path=False,accepted_actual_path_scope='Actual negative-c direct basal-to-basal Li path; original positive-c metadata retained as historical declaration',
                complete_migration_network=False,ionic_conductivity_S_cm=None,stable_alpha_phase_proven=False)
    (source/'winding_audit.json').write_text(json.dumps(report,indent=2))
    (source/'executed_winding_analyzer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(report))


if __name__=='__main__':main()
