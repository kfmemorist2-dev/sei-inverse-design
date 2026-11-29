"""Materialize the independently audited gamma phosphate finite-strain tensor."""
import json
from pathlib import Path
import zipfile

import numpy as np
from pymatgen.core import Structure

from audit_gamma_refined_mixed_strains_v1 import CASE, audit
from crystal_property_ingest import sha, store_elastic
from neb_raw_identity_contract import paw_signature


def ingest_gamma_finite_strain(connection, root):
    registry = json.loads((root/'config/job_registry.json').read_bytes())
    audit_file = registry.get('gamma_refined_all12_actual_raw_audit')
    if not audit_file:
        return []
    path = root/audit_file
    recorded = json.loads(path.read_bytes())
    if sha(path.with_suffix('.executed_analyzer.py').read_bytes()) != recorded['analyzer_sha256']:
        raise ValueError('Executed finite-strain auditor differs')
    checked = audit()
    for field in set(checked) | set(recorded):
        if field != 'checked_utc' and checked.get(field) != recorded.get(field):
            raise ValueError('Reconstructed gamma audit differs: '+field)
    if not checked['elastic_properties_admitted'] or len(checked['actual_raw_samples']) != 24:
        raise ValueError('Gamma tensor did not pass the full strain gate')

    phase_id = 'COD:9011924'
    phase = connection.execute('SELECT formula, source, source_id, spacegroup_number FROM single_phase WHERE id=?', (phase_id,)).fetchone()
    if phase != ('Li3PO4','COD','9011924',62):
        raise ValueError('Gamma phosphate seed identity differs')
    package = root/'deployment'/CASE
    config = json.loads((package/'manifest.json').read_bytes())
    original = json.loads((package/'source_all24_raw_audit.json').read_bytes())
    baseline = config['baseline_archive']
    archive_path = root/'results/server_bundles'/baseline['file']
    parent_prefix = 'campaigns/polymorph_relax_continuation_v1/gamma_Li3PO4/job_194844/relax2/'
    with zipfile.ZipFile(archive_path) as archive:
        payload = archive.read(parent_prefix+'CONTCAR')
        xml = archive.read(parent_prefix+'vasprun.xml')
    parent = original['parent_raw_audit']
    if payload != (package/'parent_POSCAR').read_bytes() or sha(payload) != parent['CONTCAR_sha256'] or sha(xml) != parent['XML_sha256']:
        raise ValueError('Undisplaced gamma DFT parent differs')
    structure = Structure.from_str(payload.decode(), fmt='poscar')
    tensor = checked['tensor']
    method = dict(algorithm='relaxed-ion finite strain, Green-Lagrange strain and second Piola-Kirchhoff stress',
                  ENCUT_eV=config['ENCUT_eV'], kmesh=config['kmesh'], actual_XML_PAW_signature=paw_signature(xml),
                  Voigt_order=['xx','yy','zz','yz','xz','xy'], coordinate_frame='actual VASP Cartesian axes',
                  Cij_representation='raw full-range tensor; VRH evaluated on the symmetric part')
    scope = dict(phase='Li3PO4', polymorph='gamma Pnma', atoms=len(structure), charge_e=0, NELECT=152,
                 parent_phase_link_scope='COD lineage; observations attach to actual relaxed DFT parent',
                 full_phonon_stability_verified=False, fracture_toughness_assigned=False,
                 absolute_conductivity_assigned=False)
    controls = dict(tensor_gate=tensor['limits'], maximum_asymmetry_GPa=tensor['maximum_asymmetry_GPa'],
                    relative_tensor_range_difference=tensor['relative_tensor_range_difference'],
                    B_G_range_sensitivity=tensor['B_G_range_sensitivity'],
                    normal_force_limit_eV_A=checked['normal_force_limit_eV_A'],
                    shear_force_limit_eV_A=checked['shear_force_limit_eV_A'],
                    cutoff_kpoint_tensor_sensitivity_verified=False, full_phonon_stability_verified=False)
    provenance = dict(source_parent_archive=baseline, source_parent_prefix=parent_prefix, raw_parent=parent,
                      package_manifest_sha256=checked['package_manifest_sha256'],
                      original_full24_audit_sha256=checked['source_audit_sha256'],
                      refined_normal_points=checked['refined_raw_evidence'],
                      original_shear_points=checked['original_shear_raw_evidence'],
                      importer_sha256=sha(Path(__file__).read_bytes()), new_DFT_performed=False)
    imported = store_elastic(connection, 'DFT:L2:gamma_Li3PO4:finite_strain:job195252',
                             phase_id, method, scope, audit_file, sha(path.read_bytes()), provenance,
                             payload, structure, np.asarray(tensor['C_raw_GPa']), tensor['properties'], controls,
                             calculation_type='relaxed_ion_finite_strain_elastic')
    return [imported]
