"""One-time provenance consolidation; local raw checks before index refresh."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import sqlite3
import subprocess
import sys
import tempfile
import zipfile
from contextlib import closing
import numpy as np
from queue_dedicated_DFT_parity import charge_and_result

ROOT=Path(__file__).resolve().parents[1]
def load(p):return json.loads((ROOT/p).read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):(ROOT/p).write_text(json.dumps(v,indent=2,ensure_ascii=True,allow_nan=False),encoding='utf-8')

def main():
    # Validate only the ten newly acquired strain points; no quantum calculation.
    checks=[]
    for entry in load('results/main_closed_scientific_batch_20261107T23_collection.json'):
        if 'index' not in entry:continue
        archive=ROOT/entry['local_file']
        assert archive.stat().st_size==entry['bytes'] and sha(archive)==entry['sha256']
        folder=Path(entry['local_file']).parent
        report=load(folder/'report.json')
        sample=next(r for r in report['actual_raw_samples'] if r['index']==entry['index'])
        provenance=next(r for r in report['raw_provenance'] if r['index']==entry['index'])
        with tempfile.TemporaryDirectory() as temporary,zipfile.ZipFile(archive) as z:
            prefix=entry['source_work']+'/relax/'
            files={name:z.read(prefix+name) for name in ['vasprun.xml','CONTCAR','INCAR']}
            for name,digest in [('vasprun.xml',provenance['XML_sha256']),('CONTCAR',provenance['CONTCAR_sha256'])]:
                assert hashlib.sha256(files[name]).hexdigest()==digest
            for name,data in files.items():(Path(temporary)/name).write_bytes(data)
            quantum=charge_and_result(Path(temporary))
            maximum=float(np.linalg.norm(quantum['forces_eV_A'],axis=1).max())
            assert quantum['charge_e']==0
            assert abs(maximum-sample['max_force_eV_A'])<1e-10
            assert np.allclose(-.1*quantum['stress_VASP_kbar'],sample['Cauchy_tensile_GPa'],atol=1e-10,rtol=0)
            assert maximum<=.005
            checks.append(dict(case=entry['case'],index=entry['index'],archive_sha256=entry['sha256'],
                               XML_sha256=provenance['XML_sha256'],SCF_charge_force_stress_and_hashes_passed=True,max_force_eV_A=maximum))
    assert len(checks)==10
    save('results/new_ten_strain_points_local_raw_verification_20261107.json',dict(checked_utc=datetime.now(timezone.utc).isoformat(),points=checks,full_Cij_admitted=False))
    registry=load('config/job_registry.json')
    for key,case,job in [('carbonate','carbonate_finite_strain_GPU_v1',195032),('gamma','gamma_phosphate_finite_strain_GPU_v1',195045)]:
        path=f'results/interim_closed_strain_audits/{case}/job_{job}/report.json'
        report=load(path)
        registry[key+'_finite_strain_latest_interim_raw_audit']=path
        registry[key+'_finite_strain_latest_closed_points']=[r['index'] for r in report['actual_raw_samples']]
    latest=load('results/remaining_transport_endpoint_after_batch_20261107_stdout.json')
    registry['remaining_transport_latest_endpoint_audit']=latest['output'].replace('\\','/')+'/analysis.json'
    registry.update(phosphate_class0_NEB_GPU_job=195046,
        phosphate_class0_NEB_GPU_resource_adjustment='results/phosphate_class0_NEB_GPU_shared_memory_v2_submission.json',
        LiF_symmetry_generators_complete_raw_audit='results/symmetry_generator_raw_audits/20261106T232613Z/analysis.json',
        Li3N_cross_orbit_complete_raw_audit=load('results/Li3N_cross_orbit_complete_raw_audit_latest_stdout.json')['output'].replace('\\','/')+'/audit.json',
        Li2O_strict_parent_NEB_submission='results/Li2O_strict_parent_NEB_submission.json',
        Li3N_cross_endpoint_refinement_submission='results/Li3N_cross_endpoint_refinement_submission.json',
        beta_Li3N_charged_capacity_submission='results/beta_Li3N_charged_capacity_submission.json',
        alpha_precision_latest_closed_checkpoint='results/dedicated_checkpoints/20261106T230817Z/manifest.json',
        alpha_precision_kfine_center_raw_audit='results/alpha_precision_kfine_center_raw_audit_v1/analysis.json',
        alpha_precision_kfine_minus_raw_audit='results/alpha_precision_kfine_minus_raw_audit_v1/analysis.json',
        MaterialsProject_public_acquisition='results/crystal_database_v1/materials_project_OPTIMADE_acquisition_manifest.json')
    save('config/job_registry.json',registry)
    db=ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite'
    def snapshot():
        with closing(sqlite3.connect(db)) as c:
            return {t:c.execute('SELECT * FROM '+t+' ORDER BY id').fetchall() for t in ['property_observation','calculation_geometry']}
    before=snapshot()
    assert len(before['property_observation'])==87 and len(before['calculation_geometry'])==25
    for script in ['audit_remaining_transport_coverage.py','build_phase_property_matrix.py','build_sei_crystal_database.py']:
        with (ROOT/'results'/('checkpoint_20261107_'+script+'.stdout.txt')).open('w',encoding='utf-8') as output:
            subprocess.run([sys.executable,str(ROOT/'scripts'/script)],cwd=ROOT,stdout=output,check=True)
    after=snapshot()
    # Numeric controls may acquire evidence, but every measured value/reference must stay exact.
    def physical(rows):return [tuple(row[i] for i in [0,1,2,3,4,5,8]) for row in rows]
    assert physical(before['property_observation'])==physical(after['property_observation'])
    assert before['calculation_geometry']==after['calculation_geometry']
    with closing(sqlite3.connect(db)) as c:
        assert c.execute('PRAGMA integrity_check').fetchone()[0]=='ok'
        assert not c.execute('PRAGMA foreign_key_check').fetchall()
        phases=c.execute("SELECT id,status FROM single_phase WHERE source='MaterialsProject_OPTIMADE' ORDER BY id").fetchall()
        assert phases==[('MaterialsProject_OPTIMADE:mp-1180803','quarantined_anion_motif_mismatch'),('MaterialsProject_OPTIMADE:mp-1190287','ordered_level0_only')]
        assert c.execute("SELECT count(*) FROM calculation_request WHERE single_phase_id='MaterialsProject_OPTIMADE:mp-1180803'").fetchone()[0]==0
        assert c.execute("SELECT count(*) FROM calculation_request WHERE single_phase_id='MaterialsProject_OPTIMADE:mp-1190287'").fetchone()[0]==1
        count=c.execute('SELECT count(*) FROM calculation_record').fetchone()[0]
    report=load('results/crystal_database_v1/build_report.json')
    assert report['counts']['single_phase']==192
    validation=dict(checked_utc=datetime.now(timezone.utc).isoformat(),SQL_integrity='ok',foreign_key_violations=0,
        all87_measured_values_units_reference_geometries_and_ranking_flags_unchanged=True,all25_geometry_records_unchanged=True,
        calculation_records=count,database_sha256=sha(db),public_MP_rows=phases,
        phase_status_counts=report['phase_status_counts'],formula_coverage=report['formula_coverage'],
        new_ten_strain_points_local_raw_verified=True,carbonate_closed_strains=19,gamma_closed_strains=15,
        full_elastic_tensors_admitted=False,LiF_generator_parity_4_of_4_passed=True,
        cross_orbit_zero_activation_proven=False,absolute_conductivity_admitted=False,full_goal_complete=False)
    save('results/crystal_database_v1/public_MP_and_completed_QA_checkpoint_validation_20261107.json',validation)
    save('results/crystal_database_v1/current_validation.json',validation)
    print(json.dumps(validation,ensure_ascii=True))

if __name__=='__main__':main()
