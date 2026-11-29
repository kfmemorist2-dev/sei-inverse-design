"""Independent actual-XML/normal-GPU identity audit for all six oxide controls."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,zipfile
import numpy as np
from audit_LiF_symmetry_generator_outputs import static_raw,gpu_activity
from neb_raw_identity_contract import paw_signature
ROOT=Path(__file__).resolve().parents[1]
JOB='Li2O_strict_parent_frozen_checks_P40_v2_20261107'
def sha(data):return hashlib.sha256(data).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--manifest',type=Path,required=True);args=p.parse_args()
    pointer=json.loads((ROOT/'results/strict_Li2O_complete_frozen_raw_stdout.json').read_bytes());summary_path=ROOT/pointer['output']/'analysis.json';summary=json.loads(summary_path.read_bytes())
    if not summary['all_expected_calls_closed'] or not summary['frozen_geometry_energy_sensitivity_accepted']:raise ValueError('Accepted complete numerical summary required')
    package=ROOT/'deployment/Li2O_strict_parent_frozen_checks_v2';config_bytes=(package/'manifest.json').read_bytes();config=json.loads(config_bytes)
    submission=json.loads((ROOT/'results/Li2O_strict_parent_frozen_checks_submission.json').read_bytes())
    if sha(config_bytes)!=summary['source_package_manifest_sha256'] or sha(config_bytes)!=submission['package_manifest_sha256']:raise ValueError('Source package differs')
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen scientific input differs')
    entry=next(r for r in json.loads(args.manifest.read_bytes())['checkpoints'] if r['job']==JOB);archive=args.manifest.parent/entry['local_file']
    if archive.stat().st_size!=entry['bytes'] or sha(archive.read_bytes())!=entry['sha256'] or entry['sha256']!=summary['source_checkpoint_sha256']:raise ValueError('Actual checkpoint differs from numerical audit')
    expected=paw_signature((ROOT/'deployment/Li2O_strict_parent_NEB_P40_v1/initial/vasprun.xml').read_bytes());checks=[];values={};prefix='queue/'+JOB+'/'
    with zipfile.ZipFile(archive) as outer:
        provenance=json.loads(outer.read(prefix+'provenance.json'));rows=json.loads(outer.read(prefix+'result.json'))['results']
        if provenance['package']!=config or provenance['PAW_sha256']!=config['expected_PAW_sha256']:raise ValueError('Actual execution provenance differs')
        if sha(outer.read(prefix+'executed_script.py'))!=submission['worker_sha256']:raise ValueError('Actual worker differs from submitted worker')
        approved=json.loads(outer.read(prefix+'backend_approval.json'))
        if not approved['accepted'] or approved['binary_sha256']!='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2':raise ValueError('Actual approved P40 backend differs')
        if len(rows)!=6 or {r['endpoint'] for r in rows}!={r['endpoint'] for r in config['records']}:raise ValueError('Six unique actual controls required')
        for spec in config['records']:
            label=spec['endpoint'];saved=next(r for r in rows if r['endpoint']==label)
            if saved['source_record']!=spec:raise ValueError('Actual source scientific record differs')
            meta=dict(config['metadata'],ENCUT_eV=spec['ENCUT_eV'],kmesh=spec['kmesh'])
            q=static_raw(outer.read(prefix+label+'_raw.zip'),package/spec['folder'],meta,expected)
            activity=gpu_activity(json.loads(outer.read(prefix+label+'_GPU_use.json')),provenance['GPU_UUID'])
            if q['XML_sha256']!=saved['XML_sha256'] or abs(q['energy_eV']-saved['energy_eV'])>1e-10 or not np.allclose(q['forces_eV_A'],saved['forces_eV_A'],atol=1e-10,rtol=0):raise ValueError('Actual quantum derivatives differ from saved control')
            audited=next(r for r in summary['raw_quantum_checks'] if r['endpoint']==label)
            if q['XML_sha256']!=audited['XML_sha256']:raise ValueError('Actual output differs from numerical summary')
            values[label]=q['energy_eV'];checks.append(dict(endpoint=label,XML_sha256=q['XML_sha256'],ENCUT_eV=spec['ENCUT_eV'],kmesh=spec['kmesh'],actual_XML_PAW_signature=expected,normal_GPU_termination_verified=True,all_SCF_steps_verified=True,actual_GPU_activity=activity))
    differences={s:values[s+'_saddle']-values[s+'_initial'] for s in ['reference','cut1350','kfine']}
    if abs(differences['reference']-summary['reference_frozen_difference_eV'])>1e-10:raise ValueError('Actual reference difference changed')
    for row in summary['checks']:
        if abs(differences[row['setting']]-row['frozen_saddle_minus_initial_eV'])>1e-10:raise ValueError('Actual stronger-setting difference changed')
    report=dict(all6_actual_XML_PAW_GPU_normal_termination_verified=True,source_checkpoint=entry,source_package_manifest_sha256=sha(config_bytes),numerical_summary_path=summary_path.relative_to(ROOT).as_posix(),numerical_summary_sha256=sha(summary_path.read_bytes()),checks=checks,independently_reconstructed_frozen_energy_differences_eV=differences,new_DFT_calculations=0,full_stronger_setting_path_reoptimization=False,size_convergence=False,ionic_conductivity_S_cm=None,analyzer_sha256=sha(Path(__file__).read_bytes()))
    out=ROOT/'results/strict_Li2O_complete_frozen_identity_audit_v1.json';out.write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(dict(output=out.relative_to(ROOT).as_posix(),six_actual_identity_checks_passed=True,frozen_energy_differences_eV=differences,checked_utc=datetime.now(timezone.utc).isoformat())))


if __name__=='__main__':main()
