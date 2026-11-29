"""Submit four prepared GPU queries only after complete matching source audits."""
from pathlib import Path
import hashlib,json,subprocess
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    registry=json.loads((ROOT/'config/job_registry.json').read_text(encoding='utf-8'))
    audit_path=ROOT/registry['Li2O_strict_parent_frozen_raw_audit'];audit=json.loads(audit_path.read_bytes())
    identity_path=ROOT/registry['Li2O_strict_parent_complete_frozen_identity_audit'];identity=json.loads(identity_path.read_bytes())
    if not audit['all_expected_calls_closed'] or not audit['frozen_geometry_energy_sensitivity_accepted'] or not identity['all6_actual_XML_PAW_GPU_normal_termination_verified'] or identity['numerical_summary_sha256']!=sha(audit_path):raise ValueError('Matching complete raw numeric and identity audits required')
    out=ROOT/'deployment/Li2O_strict_parent_generator_checks_v1';manifest=json.loads((out/'manifest.json').read_bytes());meta=manifest['metadata']
    prepared=json.loads((ROOT/'results/Li2O_strict_parent_generator_preparation.json').read_bytes())
    if sha(out/'manifest.json')!=prepared['package_manifest_sha256'] or meta['required_source_cut_k_package_manifest_sha256']!=audit['source_package_manifest_sha256'] or identity['source_package_manifest_sha256']!=audit['source_package_manifest_sha256']:raise ValueError('Prepared query source differs from completed controls')
    for name,digest in manifest['files'].items():
        if sha(out/name)!=digest:raise ValueError('Frozen query input differs')
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='Li2O_strict_parent_generators_P40_v1_20261107';alias='queue_Li2O_strict_parent_generators_v1.py'
    observed=subprocess.check_output(['ssh','-o','BatchMode=yes',host,f'test ! -e {remote}/deployment/{out.name} && test ! -e {remote}/queue/{job} && test ! -e {remote}/scripts/{alias} && squeue -h -o "%i %u %T %j"'],text=True)
    if observed.strip():raise ValueError('Dedicated Slurm reservation requires inspection')
    worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py'
    if sha(worker)!='3ed65b253fac28e5365299d648e60d104d1372ac113cb704ee2f64f7f79c08b8':raise ValueError('Approved shared worker differs')
    subprocess.run(['scp','-r',str(out),host+':'+remote+'/deployment/'],check=True)
    subprocess.run(['scp',str(worker),host+':'+remote+'/scripts/'+alias],check=True)
    command=f'cd {remote} || exit 2\nnohup runtime/p40_CPU_portable_v1_20261105/bin/python scripts/{alias} --project {remote} --job {job} --package {out.name} --host-kind p40 --gpu 1 > queue/{job}.launcher.log 2>&1 < /dev/null &\n'
    subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,timeout=20)
    receipt=dict(job=job,GPU=1,package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha(out/'manifest.json'),worker_sha256=sha(worker),source_complete_numeric_audit=audit_path.relative_to(ROOT).as_posix(),source_complete_numeric_audit_sha256=sha(audit_path),source_complete_identity_audit=identity_path.relative_to(ROOT).as_posix(),source_complete_identity_audit_sha256=sha(identity_path),new_static_queries=4,existing_actual_reference_calls_reused=2,waits_for_existing_escape_and_LiF_GPU1_queue=True,CPU_scientific_fallback=False,initial_little_group_only=True,full_kinetic_network_verified=False)
    (ROOT/'results/Li2O_strict_parent_generators_submission.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt))


if __name__=='__main__':main()
