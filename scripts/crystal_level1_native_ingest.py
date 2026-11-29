"""Admit completed Level1-parent native elasticity at its undisplaced geometry."""
from pathlib import Path
import json
import zipfile
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar
from crystal_property_ingest import sha, encode, store_elastic
from audit_Level1_parent_native_case_v1 import audit as audit_licl


def ingest_closed_level1_native(connection, root):
    registry = json.loads((root/'config/job_registry.json').read_bytes())
    imported = []
    for case, file in sorted(registry.get('crystal_Level1_parent_native_closed_raw_audits', {}).items()):
        if case != 'LiCl_COD9008665':
            raise ValueError('No independent raw auditor registered for this native case')
        path = root/file
        recorded = json.loads(path.read_bytes())
        if sha(path.with_suffix('.executed_analyzer.py').read_bytes()) != recorded['analyzer_sha256']:
            raise ValueError('Executed native auditor identity differs')
        checked = audit_licl(path.parent/'collection_receipt.json')
        for key in ['case', 'source_job', 'raw_native_outputs_verified', 'numerical_elastic_QA_passed',
                    'source_archive_receipt', 'source_parent_CONTCAR_sha256', 'source_parent_audit_sha256',
                    'Cij_GPa', 'properties', 'controls', 'raw_evidence', 'native_calibration', 'gamma_soft_mode_flag']:
            if encode(checked[key]) != encode(recorded[key]):
                raise ValueError('Retained native audit differs from independently reconstructed raw: '+key)
        if not checked['raw_native_outputs_verified'] or not checked['numerical_elastic_QA_passed']:
            raise ValueError('Native elastic numerical QA has not passed')
        config = json.loads((root/'deployment/LiCl_Level2_native_GPU_v1/manifest.json').read_bytes())
        meta = config['metadata']
        parent = json.loads((root/meta['source_Level1_raw_audit']).read_bytes())
        phase_id = parent['material_id']
        parent_calc = f"DFT:L1:{case}:job{parent['source_job']}:final_static"
        linked = connection.execute('SELECT single_phase_id FROM calculation_record WHERE id=?', (parent_calc,)).fetchone()
        if linked is None or linked[0] != phase_id:
            raise ValueError('Admitted Level1 reference lineage absent')
        prefix = f"campaigns/Level1_parent_native_elastic_GPU_v1/{case}/job_{checked['source_job']}/base0075/"
        with zipfile.ZipFile(root/checked['source_archive_receipt']['local_file']) as archive:
            payload = archive.read(prefix+'POSCAR')
            if sha(payload) != checked['source_parent_CONTCAR_sha256']:
                raise ValueError('Elastic input is not the independently audited undisplaced parent')
            structure = Structure.from_str(payload.decode(), fmt='poscar')
            incar = dict(Incar.from_str(archive.read(prefix+'INCAR').decode()))
        evidence = next(row for row in checked['raw_evidence'] if row['label']=='base0075')
        method = dict(INCAR=incar, kmesh=evidence['kmesh'], actual_XML_PAW_signature=parent['actual_PAW_signature'],
                      Voigt_order=['xx','yy','zz','yz','xz','xy'], coordinate_frame='actual VASP Cartesian axes',
                      parent_geometry_role='undisplaced native POSCAR, exact original relaxed CONTCAR bytes',
                      Cij_representation='raw native halfstep tensor; VRH on symmetric part')
        scope = dict(phase=meta['phase'], atoms=len(structure), charge_e=0, NELECT=meta['NELECT'],
                     gamma_soft_mode_flag=checked['gamma_soft_mode_flag'],
                     source_CIF_properties_reassigned=False, original_experimental_seed_phase_id=phase_id,
                     native_halfstep_numerical_QA=True, strict_parent_geometry_passed=True,
                     full_phonon_stability_verified=False, fracture_toughness_assigned=False,
                     absolute_conductivity_assigned=False,
                     parent_phase_link_scope='source lineage; numerical observations belong to stored actual DFT geometry')
        controls = dict(tensor_comparison=checked['controls'], parent_force_limit_eV_A=.005,
                        parent_stress_component_limit_GPa=.05, full_phonon_stability_verified=False,
                        numerical_QA_is_not_full_phase_or_multiphase_admission=True)
        provenance = dict(source_archive=checked['source_archive_receipt'], parent_Level1_calculation=parent_calc,
                          raw_evidence=checked['raw_evidence'], native_host_calibration=checked['native_calibration'],
                          source_parent_audit=meta['source_Level1_raw_audit'],
                          source_parent_audit_sha256=checked['source_parent_audit_sha256'],
                          importer_sha256=sha(Path(__file__).read_bytes()), new_DFT_performed=False)
        calc = f"DFT:L2:{case}:native:job{checked['source_job']}"
        imported.append(store_elastic(connection, calc, phase_id, method, scope, file, sha(path.read_bytes()),
                                      provenance, payload, structure, np.asarray(checked['Cij_GPa']),
                                      checked['properties'], controls))
        request = phase_id+':L2_native_elastic:job'+str(checked['source_job'])
        row = connection.execute('SELECT request_json FROM calculation_request WHERE id=?', (request,)).fetchone()
        if row is None:
            raise ValueError('Original native request missing')
        updated = json.loads(row[0])
        updated.update(runtime_state_requires_refresh=False, elastic_properties_calculated=True,
                       elastic_properties_admitted=True, source_raw_audit=file,
                       actual_calculation_id=calc, full_phonon_stability_verified=False,
                       multiobjective_ranking_admitted=False)
        connection.execute('UPDATE calculation_request SET status=?,request_json=? WHERE id=?',
                           ('closed_native_elastic_raw_audited_numerical_scope_only', encode(updated), request))
    return imported
