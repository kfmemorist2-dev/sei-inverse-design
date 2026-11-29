"""Replay geometry-only restart sources and every new quantum step before a 24-point fit."""
import json,zipfile,subprocess,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from audit_carbonate_chunked_pilot_v3 import ROOT,source_preflight,audit_leaf,sha,audit as audit_original_point
from finite_strain_DFT_contract import fit
from audit_gamma_all_closed_strains_v1 import independent_fit
CASE='carbonate_failed_points_restart_GPU_v4'
def audit():
    prepared=source_preflight();original,oldcfg,_=prepared
    package=ROOT/'deployment'/CASE;cfg=json.loads((package/'manifest.json').read_bytes());submission=json.loads((ROOT/'results/carbonate_failed_restart_GPU_v4_submission.json').read_bytes())
    assert sha((package/'manifest.json').read_bytes())==submission['package_manifest_sha256']
    for name,digest in cfg['files'].items():assert sha((package/name).read_bytes())==digest
    for key in ('points','force_limit_eV_A','actual_PAW_signature','required_binary_sha256','expected_PAW_sha256'):
        assert cfg[key]==oldcfg[key],key
    assert (package/'template_INCAR').read_bytes()==(original/'template_INCAR').read_bytes()
    assert (package/'KPOINTS').read_bytes()==(original/'KPOINTS').read_bytes()
    reports=[]
    for job,index in ((196880,18),(196547,22)):
        seedcfg=cfg['restart_sources'][str(index)];sourcejob=seedcfg['source_job']
        source_receipt=json.loads((ROOT/f'results/failed_carbonate_chunks_20261114/job{sourcejob}.json').read_bytes())
        source_archive=ROOT/f'results/failed_carbonate_chunks_20261114/job{sourcejob}.zip'
        assert sha(source_archive.read_bytes())==seedcfg['source_archive_sha256']==source_receipt['sha256']
        position=(original/oldcfg['points'][index]['POSCAR_file']).read_bytes();source_checks=[]
        with zipfile.ZipFile(source_archive) as z:
            prefix=f"campaigns/{oldcfg['case']}/point_{index:02d}/job_{sourcejob}/"
            rows=json.loads(z.read(prefix+'partial_result.json'))['points']
            for number,reported in enumerate(rows,1):
                assert reported['label']==f'relax_chunk_{number:02d}'
                actual,proof,position=audit_leaf(z,prefix+reported['label']+'/',position,True,original,oldcfg,sourcejob,index)
                assert all(actual[k]==reported[k] for k in actual)
                source_checks.append(dict(actual,**proof))
        assert source_checks==seedcfg['closed_chunks']
        assert sha(position)==seedcfg['restart_seed_sha256'] and position==(package/seedcfg['POSCAR_file']).read_bytes()
        folder=ROOT/f'results/carbonate_restart_raw_20261117/job{job}';receipt=json.loads((folder/f'job{job}.json').read_bytes());archive=folder/f'job{job}.zip'
        assert archive.stat().st_size==receipt['bytes'] and sha(archive.read_bytes())==receipt['sha256']
        accounting=subprocess.check_output(['ssh','battery-server',f'sacct -X -j 196547_{index} -n -P -o JobIDRaw,State,ExitCode,NodeList'],text=True)
        matches=[r.split('|') for r in accounting.splitlines() if r.split('|')[0]==str(job)]
        assert len(matches)==1 and matches[0][1:3]==['COMPLETED','0:0']
        proofs=[];consecutive=0
        with zipfile.ZipFile(archive) as z:
            prefix=f'campaigns/{CASE}/point_{index:02d}/job_{job}/'
            assert z.read(prefix+'executed_driver.py')==(package/'run_carbonate_chunked_force_refinement_GPU_v2.py').read_bytes()
            assert json.loads(z.read(prefix+'frozen_manifest.json'))==cfg
            state=json.loads(z.read(prefix+'status.json'));saved=json.loads(z.read(prefix+'result.json'))
            assert state['stage']=='closed_point_requires_raw_audit' and state['Slurm_job']==str(job) and state['hostname']==matches[0][3]
            assert not state['DFT_property_admitted'] and not state['CPU_fallback_allowed']
            assert state['package_manifest_sha256']==submission['package_manifest_sha256']
            rows=saved['points'];labels=[r['label'] for r in rows];chunks=labels[:-1]
            assert 2<=len(chunks)<=64 and chunks==[f'relax_chunk_{i:02d}' for i in range(1,len(chunks)+1)] and labels[-1]=='final_static'
            assert json.loads(z.read(prefix+'partial_result.json'))['points']==rows
            actual_labels={n[len(prefix):].split('/')[0] for n in z.namelist() if n.startswith(prefix) and n.endswith('/vasprun.xml')}
            assert actual_labels==set(labels)
            for reported in rows:
                label=reported['label'];relax=label!='final_static'
                actual,proof,continuation=audit_leaf(z,prefix+label+'/',position,relax,package,cfg,job,index)
                assert all(actual[k]==reported[k] for k in actual)
                proofs.append(dict(label=label,**actual,**proof))
                if relax:
                    consecutive=consecutive+1 if actual['point_force_accepted'] else 0
                    assert consecutive<2 or label==chunks[-1]
                    position=continuation
            assert consecutive==2 and actual['point_force_accepted'] and saved['provisional_point_accepted']
            assert saved['index']==index and saved['point']==cfg['points'][index] and not saved['strained_cell_zero_stress_gate_applied'] and not saved['DFT_property_admitted']
        reports.append(dict(point=cfg['points'][index],source_job=job,source_seed_replayed=True,raw_checks=proofs,final_reference=proofs[-1],raw_recovery_strain_point_accepted=True))
    previous=json.loads((ROOT/'results/carbonate_tight_closed_audit_20261117.json').read_bytes())
    points=[audit_original_point(ROOT/r['source_archive_receipt']['local_file'].rsplit('/',1)[0]/'collection_receipt.json',prepared=prepared) for r in previous['raw_points']]
    points+=reports;assert len(points)==24 and {p['point']['index'] for p in points}==set(range(24))
    samples=[dict(index=p['point']['index'],deformation_gradient=p['point']['deformation_gradient'],Cauchy_tensile_GPa=p['final_reference']['Cauchy_tensile_GPa'],max_force_eV_A=p['final_reference']['max_force_eV_A']) for p in points]
    tensor=fit(samples,cfg['force_limit_eV_A'],cfg['tensor_relative_range_limit'],cfg['tensor_asymmetry_limit_GPa'],cfg['B_G_range_limit']);independent=independent_fit(samples,cfg['points'])
    assert np.allclose(tensor['C_raw_GPa'],independent['full'],atol=1e-8,rtol=0)
    report=dict(raw_points=points,tensor=tensor,full_phonon_stability_verified=False,tensor_cutoff_and_kpoint_sensitivity_verified=False,elastic_properties_admitted=bool(tensor['accepted']),analyzer_sha256=sha(Path(__file__).read_bytes()))
    return report
def main():
    report=audit();tensor=report['tensor']
    target=ROOT/'results/carbonate_complete24_replacement_raw_audit_20261117.json';assert not target.exists();target.write_text(json.dumps(report,indent=2),encoding='utf-8')
    target.with_suffix('.executed_analyzer.py').write_bytes(Path(__file__).read_bytes());print(json.dumps(dict(points=24,tensor=tensor)))
if __name__=='__main__':main()
