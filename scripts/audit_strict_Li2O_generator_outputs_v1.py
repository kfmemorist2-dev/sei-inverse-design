"""Audit actual oxide references/queries; reference-only mode admits no queries."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,zipfile
import numpy as np
from ase.io import read
from audit_LiF_symmetry_generator_outputs import static_raw,gpu_activity,verify_query_geometry,compare_transformed
from audit_defect_path_symmetry import rotation_group
ROOT=Path(__file__).resolve().parents[1]
JOB='Li2O_strict_parent_generators_P40_v1_20261107'
def sha(data):return hashlib.sha256(data).hexdigest()


def main():
    parser=argparse.ArgumentParser();mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--reference-only',action='store_true');mode.add_argument('--checkpoint-manifest',type=Path);args=parser.parse_args()
    package=ROOT/'deployment/Li2O_strict_parent_generator_checks_v1';config_bytes=(package/'manifest.json').read_bytes();config=json.loads(config_bytes);meta=config['metadata']
    prepared=json.loads((ROOT/'results/Li2O_strict_parent_generator_preparation.json').read_bytes())
    if prepared['package_manifest_sha256']!=sha(config_bytes):raise ValueError('Prepared query contract differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen query package member differs')
    if meta['prospective_absolute_energy_difference_limit_eV']!=.001 or meta['prospective_maximum_force_component_difference_limit_eV_A']!=.0001:raise ValueError('Prospective parity targets differ')
    graph=json.loads((package/'source_actual_periodic_graph.json').read_bytes())
    if sha((package/'source_actual_periodic_graph.json').read_bytes())!=meta['source_symmetry_audit_sha256']:raise ValueError('Actual geometric source differs')
    generators=graph['actual_initial_rotation_generators']
    if len(rotation_group([np.rint(r['fractional_rotation']).astype(int) for r in generators]))!=24:raise ValueError('Actual initial rotation group not covered')
    saved=json.loads((package/'existing_fresh_reference.json').read_bytes());entry=saved['source_checkpoint'];manifest=ROOT/saved['source_checkpoint_manifest']
    if entry not in json.loads(manifest.read_bytes())['checkpoints']:raise ValueError('Actual retained reference entry missing')
    archive=manifest.parent/entry['local_file']
    if archive.stat().st_size!=entry['bytes'] or sha(archive.read_bytes())!=entry['sha256']:raise ValueError('Actual reference archive differs')
    audit_path=ROOT/saved['source_raw_audit']
    if sha(audit_path.read_bytes())!=saved['source_raw_audit_sha256']:raise ValueError('Original reference raw audit differs')
    refs={};prefix='queue/'+entry['job']+'/'
    with zipfile.ZipFile(archive) as outer:
        provenance=json.loads(outer.read(prefix+'provenance.json'));old=provenance['package'];old_package=ROOT/'deployment'/old['metadata']['case']
        if old!=json.loads((old_package/'manifest.json').read_bytes()) or provenance['PAW_sha256']!=config['expected_PAW_sha256']:raise ValueError('Reference executed contract differs')
        for label in ['initial','saddle']:
            ref=saved['references'][label];raw=outer.read(prefix+'reference_'+label+'_raw.zip')
            if sha(raw)!=ref['raw_call_archive_sha256']:raise ValueError('Actual reference call archive differs')
            q=static_raw(raw,old_package/('reference_'+label),meta,ref['actual_XML_PAW_signature'])
            q['actual_GPU_activity']=gpu_activity(json.loads(outer.read(prefix+'reference_'+label+'_GPU_use.json')),provenance['GPU_UUID'])
            if q['XML_sha256']!=ref['XML_sha256'] or abs(q['energy_eV']-ref['energy_eV'])>1e-12 or not np.allclose(q['forces_eV_A'],ref['forces_eV_A'],atol=1e-12,rtol=0):raise ValueError('Retained reference derivatives differ from raw quantum output')
            refs[label]=q
    residuals={}
    for spec in config['records']:
        op=generators[spec['generator_index']]
        if op!=spec['actual_operator']:raise ValueError('Query generator differs from actual initial little group')
        residuals[spec['endpoint']]=verify_query_geometry(read(package/spec['folder']/'POSCAR',format='vasp'),refs[spec['geometry']],op)
        target=compare_transformed(spec['expected_energy_from_existing_reference_eV'],spec['analytically_rotated_expected_force_eV_A'],refs[spec['geometry']],op,1e-10,1e-10)
        if not target['actual_energy_force_parity_accepted'] or not spec['expected_values_are_comparison_targets_not_new_DFT_labels']:raise ValueError('Analytical comparison target differs from existing raw reference')
    checks=[];checkpoint=None
    if args.checkpoint_manifest:
        submitted=json.loads((ROOT/'results/Li2O_strict_parent_generators_submission.json').read_bytes())
        if submitted['package_manifest_sha256']!=sha(config_bytes):raise ValueError('Submitted query package differs')
        control_path=ROOT/submitted['source_complete_numeric_audit'];identity_path=ROOT/submitted['source_complete_identity_audit']
        if sha(control_path.read_bytes())!=submitted['source_complete_numeric_audit_sha256'] or sha(identity_path.read_bytes())!=submitted['source_complete_identity_audit_sha256']:raise ValueError('Frozen source admission evidence differs')
        control=json.loads(control_path.read_bytes());identity=json.loads(identity_path.read_bytes())
        if not identity['all6_actual_XML_PAW_GPU_normal_termination_verified'] or identity['numerical_summary_sha256']!=sha(control_path.read_bytes()):raise ValueError('Complete actual source identity evidence required')
        if not control['all_expected_calls_closed'] or not control['frozen_geometry_energy_sensitivity_accepted'] or control['source_package_manifest_sha256']!=meta['required_source_cut_k_package_manifest_sha256']:raise ValueError('Source cut/k controls are not accepted for this package')
        checkpoint=next(r for r in json.loads(args.checkpoint_manifest.read_bytes())['checkpoints'] if r['job']==JOB);archive=args.checkpoint_manifest.parent/checkpoint['local_file']
        if archive.stat().st_size!=checkpoint['bytes'] or sha(archive.read_bytes())!=checkpoint['sha256']:raise ValueError('New query transfer identity differs')
        prefix='queue/'+JOB+'/'
        with zipfile.ZipFile(archive) as outer:
            provenance=json.loads(outer.read(prefix+'provenance.json'));rows=json.loads(outer.read(prefix+'result.json'))['results']
            if provenance['package']!=config or provenance['PAW_sha256']!=config['expected_PAW_sha256']:raise ValueError('Actual query execution contract differs')
            if len(rows)!=4 or {r['endpoint'] for r in rows}!={r['endpoint'] for r in config['records']}:raise ValueError('Four unique expected actual query calls required')
            for spec in config['records']:
                label=spec['endpoint'];row=next(r for r in rows if r['endpoint']==label)
                if row['source_record']!=spec:raise ValueError('Actual query source record differs')
                q=static_raw(outer.read(prefix+label+'_raw.zip'),package/spec['folder'],meta,refs[spec['geometry']]['actual_PAW_signature'])
                activity=gpu_activity(json.loads(outer.read(prefix+label+'_GPU_use.json')),provenance['GPU_UUID'])
                if q['XML_sha256']!=row['XML_sha256'] or abs(q['energy_eV']-row['energy_eV'])>1e-10 or not np.allclose(q['forces_eV_A'],row['forces_eV_A'],atol=1e-10,rtol=0):raise ValueError('Reported query derivatives differ from actual quantum output')
                comparison=compare_transformed(q['energy_eV'],q['forces_eV_A'],refs[spec['geometry']],spec['actual_operator'],.001,.0001)
                checks.append(dict(endpoint=label,actual_raw_query=q,actual_GPU_activity=activity,comparison=comparison))
    out=ROOT/'results/strict_Li2O_generator_raw_audits'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ');out.mkdir(parents=True,exist_ok=False)
    result=dict(reference_only=args.reference_only,actual_existing_references_reaudited=refs,query_geometry_residuals_A=residuals,checks=checks,
        new_rotated_queries_audited=len(checks),initial_little_group_energy_force_parity_accepted=bool(len(checks)==4 and all(r['comparison']['actual_energy_force_parity_accepted'] for r in checks)),
        source_checkpoint=checkpoint,source_package_manifest_sha256=sha(config_bytes),initial_rotation_group_order=24,full_pristine_spacegroup_parity_verified=False,
        kinetic_network_verified=False,size_convergence=False,ionic_conductivity_S_cm=None,production_transport_admitted=False,
        scope='Only two actual initial little-group generators at two fixed geometries. Reference-only mode never admits any uncomputed query',analyzer_sha256=sha(Path(__file__).read_bytes()))
    (out/'analysis.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    (out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes());(out/'executed_shared_static_raw.py').write_bytes((ROOT/'scripts/audit_LiF_symmetry_generator_outputs.py').read_bytes())
    print(json.dumps(dict(output=out.relative_to(ROOT).as_posix(),reference_only=args.reference_only,existing_actual_references_reaudited=2,new_queries_audited=len(checks),initial_little_group_parity_accepted=result['initial_little_group_energy_force_parity_accepted'])))


if __name__=='__main__':main()
