"""Bind strict 24-point carbonate tensor to its actual undisplaced parent."""
import json
from pathlib import Path
import numpy as np
from pymatgen.core import Structure
from crystal_property_ingest import sha,store_elastic
from audit_carbonate_replacement_tensor_20261117 import audit,CASE


def raw_audit_content(report):
    # A replay may use a newer auditor. Compare every scientific field while
    # retaining both the original and replay code hashes in their own records.
    return dict({k:v for k,v in report.items() if k!='analyzer_sha256'},
                raw_points=[{k:v for k,v in point.items() if k!='analyzer_sha256'} for point in report['raw_points']])


def ingest_carbonate_strict(connection,root):
    registry=json.loads((root/'config/job_registry.json').read_bytes());name=registry.get('carbonate_complete24_strict_actual_raw_audit')
    if not name:return []
    path=root/name;retained=json.loads(path.read_bytes())
    if sha(path.with_suffix('.executed_analyzer.py').read_bytes())!=retained['analyzer_sha256']:raise ValueError('Retained carbonate auditor snapshot changed')
    checked=json.loads(json.dumps(audit(),allow_nan=False))
    if raw_audit_content(checked)!=raw_audit_content(retained):raise ValueError('Actual strict carbonate audit differs')
    if not checked['elastic_properties_admitted'] or len(checked['raw_points'])!=24:raise ValueError('Strict carbonate gate incomplete')
    package=root/'deployment'/CASE;cfg=json.loads((package/'manifest.json').read_bytes());payload=(package/'parent_POSCAR').read_bytes();structure=Structure.from_str(payload.decode(),fmt='poscar')
    seed=next(s for s in json.loads((root/'campaigns/bulk_pilot_v1/manifest.json').read_bytes()) if s['phase']=='Li2CO3');phase='COD:'+seed['cod_id']
    assert connection.execute('SELECT formula FROM single_phase WHERE id=?',(phase,)).fetchone()==('Li2CO3',)
    tensor=checked['tensor']
    method=dict(algorithm='relaxed-ion Green-Lagrange strain / second Piola-Kirchhoff stress',ENCUT_eV=1050,kmesh=[10,10,7],actual_XML_PAW_signature=cfg['actual_PAW_signature'],Voigt_order=['xx','yy','zz','yz','xz','xy'],Cij_representation='raw full-range tensor; VRH from symmetric part')
    scope=dict(phase='Li2CO3',atoms=12,NELECT=56,charge_e=0,parent_phase_link_scope='COD lineage only; actual undisplaced relaxed parent used',full_phonon_stability_verified=False,fracture_toughness_assigned=False,absolute_conductivity_assigned=False)
    controls=dict(tensor_gate=tensor['limits'],maximum_asymmetry_GPa=tensor['maximum_asymmetry_GPa'],relative_tensor_range_difference=tensor['relative_tensor_range_difference'],B_G_range_sensitivity=tensor['B_G_range_sensitivity'],cutoff_kpoint_tensor_sensitivity_verified=False)
    provenance=dict(source_package=CASE,source_package_manifest_sha256=sha((package/'manifest.json').read_bytes()),actual_raw_points=checked['raw_points'],importer_sha256=sha(Path(__file__).read_bytes()),geometry_only_restarts=True,new_DFT_performed=False)
    return [store_elastic(connection,'DFT:L2:Li2CO3:strict24:replacement196547',phase,method,scope,name,sha(path.read_bytes()),provenance,payload,structure,np.asarray(tensor['C_raw_GPa']),tensor['properties'],controls,calculation_type='relaxed_ion_finite_strain_elastic')]
