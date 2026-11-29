"""Replay the SG31 phosphate six-call frozen precision test against its actual path."""
import io,json,subprocess
from pathlib import Path
from ase.io import read
from audit_phosphate_NEB_terminal_v3 import audit as audit_path
from audit_carbonate_class2_frozen_checks_v1 import audit_archive
from audit_LiF_tight_seeded_NEB_v1 import geometry_equal
from collect_carbonate_NEB_terminal_v1 import ROOT,sha
CASE='phosphate_class0_frozen_checks_GPU_v1'
def source_preflight():
    package=ROOT/'deployment'/CASE;cfg=json.loads((package/'manifest.json').read_bytes());source=json.loads((ROOT/f'results/{CASE}_submission.json').read_bytes())
    assert sha((package/'manifest.json').read_bytes())==source['package_manifest_sha256']
    for name,digest in cfg['files'].items():assert sha((package/name).read_bytes())==digest
    prior=ROOT/'results/phosphate_class0_closed_raw_audit_20261114.json';old=json.loads(prior.read_bytes())
    current=audit_path(195884,ROOT/'results/phosphate_NEB_terminal_raw_evidence/job195884_archive195885/collection_receipt.json')
    assert {k:v for k,v in old.items() if k!='analyzer_sha256'}=={k:v for k,v in current.items() if k!='analyzer_sha256'}
    assert sha(prior.read_bytes())==cfg['source_audit_sha256'] and current['source_archive_sha256']==cfg['source_archive_sha256']
    traj=(package/'source_climb.traj').read_bytes();assert sha(traj)==current['climb_trajectory_sha256']==cfg['source_trajectory_sha256']
    images=read(io.BytesIO(traj),format='traj',index='-7:');roles={'initial':0,'saddle':current['sampled_profile']['highest_sampled_image_indices'][0]}
    for spec in cfg['records']:
        assert spec['image_index']==roles[spec['geometry']]
        geometry_equal(read(package/spec['folder']/'POSCAR',format='vasp'),images[spec['image_index']])
    source.update(driver_sha256=cfg['files']['run_controls.py'],archiver_sha256=sha((ROOT/'scripts/archive_phosphate_class0_frozen_checks_v1.py').read_bytes()))
    return package,cfg,source
def main():
    package,cfg,source=source_preflight();job=source['archive_job'];out=ROOT/f'results/phosphate_frozen_controls_raw_20261117/archive{job}';out.mkdir(parents=True,exist_ok=True)
    status=subprocess.check_output(['ssh','battery-server',f'sacct -X -j {job} -n -P -o JobIDRaw,State,ExitCode'],text=True)
    assert [str(job),'COMPLETED','0:0'] in [line.split('|')[:3] for line in status.splitlines()]
    base=f'battery-server:<HPC_ROOT>/sei_inverse_design/bundles/{CASE}/'
    for name in (f'receipt{job}.json',f'archive{job}.zip'):
        if not (out/name).exists():subprocess.run(['scp',base+name,str(out/name)],check=True)
    receipt=json.loads((out/f'receipt{job}.json').read_bytes());receipt.update(local_file=(out/f'archive{job}.zip').relative_to(ROOT).as_posix(),metadata_accounting=status)
    report=audit_archive(out/f'archive{job}.zip',receipt,package,cfg,source)
    report['analyzer_sha256']=sha(Path(__file__).read_bytes());report['shared_raw_validator_sha256']=sha((ROOT/'scripts/audit_carbonate_class2_frozen_checks_v1.py').read_bytes())
    target=out/'analysis.json';assert not target.exists();target.write_text(json.dumps(report,indent=2),encoding='utf-8')
    (out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes());(out/'shared_raw_validator.py').write_bytes((ROOT/'scripts/audit_carbonate_class2_frozen_checks_v1.py').read_bytes());print(json.dumps(report['checks']))
if __name__=='__main__':main()
