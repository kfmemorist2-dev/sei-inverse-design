"""Slurm-only archive of completed scientific stages; exclude licensed PAWs."""
from pathlib import Path
import hashlib
import json
import os
import zipfile
from datetime import datetime,timezone

ROOT=Path('<HPC_ROOT>/sei_inverse_design')


def archive_closed_strain_point(root,case,index,source_job):
    """Retain one immutable closed point without duplicating every older campaign."""
    allowed={'gamma_phosphate_finite_strain_GPU_v1','carbonate_finite_strain_GPU_v1','LiOH_soft_strain_GPU_v1'}
    if case not in allowed or not 0<=index<24 or source_job<1:raise ValueError('Whitelisted finite-strain point required')
    work=root/'campaigns'/case/f'point_{index:02d}'/f'job_{source_job}';leaf=work/'relax'
    state=json.loads((work/'status.json').read_text());result=json.loads((work/'point_result.json').read_text())
    if state['stage']!='strain_point_complete' or not result['point_force_accepted'] or result['index']!=index or not (leaf/'completed.json').exists():raise ValueError('Only actually closed accepted points may be archived')
    if hashlib.sha256((leaf/'vasprun.xml').read_bytes()).hexdigest()!=result['XML_sha256'] or hashlib.sha256((leaf/'CONTCAR').read_bytes()).hexdigest()!=result['CONTCAR_sha256']:raise ValueError('Closed point output binding differs')
    selected=[p for p in work.iterdir() if p.is_file() and p.suffix in ['.json','.py']]
    selected.extend(p for p in leaf.iterdir() if p.is_file() and p.name not in {'POTCAR','WAVECAR','CHGCAR','CHG'})
    dest=root/'bundles/point_checks';dest.mkdir(parents=True,exist_ok=True)
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ');archive=dest/f'{case}_point{index:02d}_source{source_job}_{stamp}.zip'
    with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(set(selected)):z.write(p,p.relative_to(root))
    report=dict(archive=str(archive),bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
        case=case,index=index,source_job=source_job,source_work=str(work.relative_to(root)),files=len(set(selected)),licensed_payload_included=False)
    (dest/f"archive_{os.environ['SLURM_JOB_ID']}.json").write_text(json.dumps(report,indent=2));return report

def main():
    if not os.getenv('SLURM_JOB_ID'): raise RuntimeError('Slurm allocation required')
    dest=ROOT/'bundles'; dest.mkdir(exist_ok=True)
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    summaries=[]
    for phase in sorted((ROOT/'campaigns/bulk_pilot_v1').iterdir()):
        if not phase.is_dir(): continue
        selected=[p for p in phase.iterdir() if p.is_file() and p.name!='POTCAR']
        for stage in phase.iterdir():
            if stage.is_dir() and (stage/'completed.json').exists():
                selected.extend(p for p in stage.rglob('*') if p.is_file() and p.name!='POTCAR')
        archive=dest/(phase.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)): z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase=phase.name,file=archive.name,bytes=archive.stat().st_size,
            sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    for campaign_name in ['contact_reference_DFT_v1','carbon_contact_reference_DFT_v1']:
        for phase in sorted((ROOT/'campaigns'/campaign_name).glob('*')):
            if not phase.is_dir():continue
            excluded={'POTCAR','WAVECAR','CHGCAR','CHG'}
            selected=[p for p in phase.iterdir() if p.is_file() and p.name not in excluded]
            selected.extend(p for p in [phase.parent/'manifest.json',phase.parent/'input_hashes.json'] if p.exists())
            state=json.loads((phase/'status.json').read_text()) if (phase/'status.json').exists() else {}
            failed=state.get('stage','').startswith('failed')
            for leaf in phase.iterdir():
                if leaf.is_dir() and ((leaf/'completed.json').exists() or failed):
                    selected.extend(p for p in leaf.rglob('*') if p.is_file() and p.name not in excluded)
            archive=dest/('contact_auxiliary_'+phase.name+'_'+stamp+'.zip')
            with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
                for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
            summaries.append(dict(phase=phase.name,campaign=campaign_name,kind='Li_contact_auxiliary_reference_stages',
                file=archive.name,bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    cleavage=ROOT/'campaigns/cleavage_pilot_v1'
    for case in sorted(cleavage.iterdir()) if cleavage.exists() else []:
        if not case.is_dir() or not (case/'static/completed.json').exists():continue
        selected=[p for p in case.iterdir() if p.is_file() and p.name!='POTCAR']
        selected.extend(p for p in (case/'static').rglob('*') if p.is_file() and p.name!='POTCAR')
        archive=dest/('cleavage_'+case.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase=case.name,kind='rigid_cleavage',file=archive.name,
            bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    # Endpoint and completed image-call data are immutable. Never export the
    # node-local, recomputable wavefunction cache or licensed PAW datasets.
    diffusion=ROOT/'campaigns/diffusion_pilot_v1'
    for case in sorted(diffusion.iterdir()) if diffusion.exists() else []:
        if not case.is_dir():continue
        selected=[p for p in case.iterdir() if p.is_file() and p.suffix=='.json']
        for endpoint in ['initial','final']:
            folder=case/endpoint
            if (folder/'completed.json').exists():
                selected.extend(p for p in folder.iterdir() if p.is_file() and p.name not in ['POTCAR','WAVECAR','CHGCAR'])
        for attempt in case.glob('neb_attempt_*'):
            selected.extend(p for p in attempt.glob('*.json'))
            selected.extend(p for p in attempt.glob('image*/call_*.zip') if zipfile.is_zipfile(p))
            selected.extend(p for p in attempt.glob('image*/call_*.json'))
            if (attempt/'neb_result.json').exists():
                selected.extend(p for p in attempt.iterdir() if p.suffix in ['.traj','.log'])
        if not selected:continue
        archive=dest/('diffusion_'+case.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase=case.name,kind='diffusion_endpoints_and_closed_image_calls',
            file=archive.name,bytes=archive.stat().st_size,
            sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    # New bulk-vacancy paths share the immutable per-force-call layout. The
    # nested private_paw directory and active node-local cache stay excluded.
    for attempt in sorted((ROOT/'campaigns/charged_NEB_v2').glob('*/job_*')):
        selected=[p for p in attempt.iterdir() if p.is_file() and p.suffix in ['.json','.py']]
        selected.extend(p for p in attempt.glob('image*/call_*.zip') if zipfile.is_zipfile(p))
        selected.extend(p for p in attempt.glob('image*/call_*.json') if p.is_file())
        if (attempt/'initial_images.traj').exists():selected.append(attempt/'initial_images.traj')
        if (attempt/'result.json').exists():
            selected.extend(p for p in attempt.iterdir() if p.suffix in ['.traj','.log'])
        if not selected:continue
        archive=dest/('charged_NEB_'+attempt.parent.name+'_'+attempt.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase=attempt.parent.name,kind='charged_NEB_closed_calls',file=archive.name,
            bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    hybrid=ROOT/'campaigns/electronic_hybrid_v1'
    for case in sorted(hybrid.iterdir()) if hybrid.exists() else []:
        if not case.is_dir() or not (case/'completed.json').exists():continue
        selected=[p for p in case.iterdir() if p.is_file() and p.name not in ['POTCAR','WAVECAR','CHGCAR']]
        archive=dest/('hybrid_'+case.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase=case.name,kind='independent_hybrid_electronic_check',file=archive.name,
            bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    for campaign_name,kind in [('cleavage_refinement_v1','rigid_cleavage_refinement'),
                               ('registry_force_DFT_v1','registry_force_DFT')]:
        campaign=ROOT/'campaigns'/campaign_name
        for case in sorted(campaign.iterdir()) if campaign.exists() else []:
            if not case.is_dir() or not (case/'static/completed.json').exists():continue
            selected=[p for p in case.iterdir() if p.is_file() and p.name not in ['POTCAR','WAVECAR','CHGCAR']]
            selected.extend(p for p in (case/'static').rglob('*') if p.is_file() and p.name not in ['POTCAR','WAVECAR','CHGCAR'])
            archive=dest/(kind+'_'+case.name+'_'+stamp+'.zip')
            with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
                for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
            summaries.append(dict(phase=case.name,kind=kind,campaign=campaign_name,file=archive.name,
                bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    endpoints=ROOT/'campaigns/transport_endpoints_v2'
    for case in sorted(endpoints.iterdir()) if endpoints.exists() else []:
        if not case.is_dir():continue
        for name in ['initial','final']:
            folder=case/name
            if not (folder/'relax/completed.json').exists():continue
            selected=[p for p in case.iterdir() if p.is_file() and p.name not in ['POTCAR','WAVECAR','CHGCAR']]
            selected.extend(p for p in folder.rglob('*') if p.is_file() and p.name not in ['POTCAR','WAVECAR','CHGCAR'])
            archive=dest/('transport_'+case.name+'_'+name+'_'+stamp+'.zip')
            with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
                for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
            summaries.append(dict(phase=case.name+'_'+name,kind='transport_endpoint_pilot',file=archive.name,
                bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    # Completed coherent-interface relaxation is an independent raw-data family.
    interfaces=ROOT/'campaigns/interface_pilot_v1'
    for case in sorted(interfaces.iterdir()) if interfaces.exists() else []:
        if not case.is_dir():continue
        stages=[p for p in case.iterdir() if p.is_dir() and (p/'completed.json').exists()]
        excluded={'POTCAR','WAVECAR','CHGCAR','CHG'}
        flat_completed=(case/'result.json').exists() and (case/'vasprun.xml').exists()
        if not stages and not flat_completed:continue
        if flat_completed:
            # This pilot writes directly in the case directory. A closing XML
            # tag and final result are required before archiving this leaf.
            with (case/'vasprun.xml').open('rb') as stream:
                stream.seek(max(0,(case/'vasprun.xml').stat().st_size-200))
                if b'</modeling>' not in stream.read():continue
        selected=[p for p in case.iterdir() if p.is_file() and p.name not in excluded]
        for stage in stages:selected.extend(p for p in stage.rglob('*') if p.is_file() and p.name not in excluded)
        archive=dest/('interface_'+case.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase=case.name,kind='coherent_interface_completed_stages',file=archive.name,
            bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    mechanics=ROOT/'campaigns/hybrid_mechanics_v1'
    for case in sorted(mechanics.iterdir()) if mechanics.exists() else []:
        if not case.is_dir():continue
        selected=[p for p in case.iterdir() if p.is_file() and p.name not in ['POTCAR','WAVECAR','CHGCAR']]
        for stage in case.iterdir():
            if stage.is_dir() and (stage/'completed.json').exists():
                selected.extend(p for p in stage.rglob('*') if p.is_file() and p.name not in ['POTCAR','WAVECAR','CHGCAR'])
        if not selected:continue
        archive=dest/('hybrid_mechanics_'+case.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase=case.name,kind='hybrid_mechanics_probe',file=archive.name,
            bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    for name,kind in [('GPU_migration_resume_v1','GPU_migration_resume_completed_stage'),
                      ('matched_adhesion_v1','matched_adhesion_static_reference'),
                      ('periodic_neutral_DFT_query_v1','periodic_neutral_DFT_validation')]:
        gpu_cases=ROOT/'campaigns'/name
        for stage in sorted(gpu_cases.glob('*/job_*')) if gpu_cases.exists() else []:
            if not (stage/'completed.json').exists():continue
            selected=[p for p in stage.iterdir() if p.is_file() and p.name not in {'POTCAR','WAVECAR','CHGCAR','CHG'}]
            archive=dest/(kind+'_'+stage.parent.name+'_'+stage.name+'_'+stamp+'.zip')
            with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
                for p in sorted(selected):z.write(p,p.relative_to(ROOT))
            summaries.append(dict(phase=stage.parent.name,kind=kind,file=archive.name,
                bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(selected)))
    polymorph_cases=[]
    for campaign_name in ['polymorph_GPU_v1','polymorph_GPU_LF_v2']:
        campaign=ROOT/'campaigns'/campaign_name
        if campaign.exists():polymorph_cases.extend(p for p in campaign.iterdir() if p.is_dir())
    for case in sorted(polymorph_cases):
        if not case.is_dir():continue
        selected=[p for p in case.iterdir() if p.is_file() and p.name not in {'POTCAR','WAVECAR','CHGCAR','CHG'}]
        for stage in case.iterdir():
            if stage.is_dir() and (stage/'completed.json').exists():
                selected.extend(p for p in stage.rglob('*') if p.is_file() and p.name not in {'POTCAR','WAVECAR','CHGCAR','CHG'})
        archive=dest/('polymorph_'+case.parent.name+'_'+case.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase=case.name,campaign=case.parent.name,kind='polymorph_GPU_completed_stages',file=archive.name,
            bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    continuation_cases=[]
    for campaign_name in ['polymorph_relax_continuation_v1','bulk_seed_relax_continuation_v1']:
        continuation_cases.extend((stage,campaign_name) for stage in sorted((ROOT/'campaigns'/campaign_name).glob('*/job_*')))
    for stage,campaign_name in continuation_cases:
        selected=[p for p in stage.glob('*.json') if p.is_file()]
        state_file=stage/'status.json'
        terminal_failure=state_file.exists() and json.loads(state_file.read_text()).get('stage')=='failed_requires_review'
        for leaf in stage.iterdir():
            if leaf.is_dir() and ((leaf/'completed.json').exists() or terminal_failure):
                selected.extend(p for p in leaf.iterdir() if p.is_file() and p.name not in {'POTCAR','WAVECAR','CHGCAR','CHG'})
        if not selected:continue
        tag='polymorph_continuation' if campaign_name=='polymorph_relax_continuation_v1' else 'bulk_seed_continuation'
        archive=dest/(tag+'_'+stage.parent.name+'_'+stage.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
        kind='polymorph_GPU_continuation_completed_stages' if campaign_name=='polymorph_relax_continuation_v1' else 'bulk_seed_GPU_continuation_completed_stages'
        summaries.append(dict(phase=stage.parent.name,kind=kind,
            terminal_failure_raw_retained=bool(terminal_failure),
            file=archive.name,bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    for stage in sorted((ROOT/'campaigns/native_GPU_elastic_main_v1').glob('job_*')):
        selected=[p for p in stage.glob('*.json') if p.is_file()]
        selected.extend(p for p in stage.glob('*_raw.zip') if zipfile.is_zipfile(p))
        if not selected:continue
        archive=dest/('native_GPU_elastic_main_'+stage.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase=stage.name,kind='native_GPU_elastic_main_qualification',
            file=archive.name,bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    for stage in sorted((ROOT/'campaigns/remaining_transport_classes_v1').glob('*/*/job_*')):
        selected=[p for p in stage.glob('*.json') if p.is_file()]
        terminal=(stage/'completed.json').exists()
        status=stage/'status.json'
        if status.exists():terminal |= json.loads(status.read_text()).get('stage')=='failed_requires_review'
        if terminal:
            selected.extend(stage/name for name in ['INCAR','POSCAR','KPOINTS','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout'] if (stage/name).exists())
        if not selected:continue
        archive=dest/('remaining_transport_'+stage.parent.parent.name+'_'+stage.parent.name+'_'+stage.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for path in sorted(set(selected)):z.write(path,path.relative_to(ROOT))
        summaries.append(dict(phase=stage.parent.parent.name+'_'+stage.parent.name,
            kind='remaining_transport_GPU_endpoint',file=archive.name,bytes=archive.stat().st_size,
            sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    for work in sorted((ROOT/'campaigns/auxiliary_energy_continuation_v1').glob('*/job_*')):
        selected=[p for p in work.iterdir() if p.is_file() and p.suffix in ['.json','.py']]
        state_file=work/'status.json'
        failed=state_file.exists() and json.loads(state_file.read_text()).get('stage')=='failed_requires_review'
        for iteration in work.glob('iteration_*'):
            selected.extend(p for p in iteration.glob('*.json') if p.is_file())
            for leaf in iteration.iterdir():
                if leaf.is_dir() and ((leaf/'completed.json').exists() or failed):
                    selected.extend(p for p in leaf.iterdir() if p.is_file() and p.name not in {'POTCAR','WAVECAR','CHGCAR','CHG'})
        if not selected:continue
        archive=dest/(f'auxiliary_continuation_{work.parent.name}_{work.name}_{stamp}.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase=work.parent.name,kind='auxiliary_energy_continuation_scientific_stages',file=archive.name,
            bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    strain_campaigns=['gamma_phosphate_finite_strain_GPU_v1','carbonate_finite_strain_GPU_v1','alpha_Li3N_softmode_GPU_v1']
    for point in sorted(p for name in strain_campaigns for p in (ROOT/'campaigns'/name).glob('point_*/job_*')):
        selected=[p for p in point.iterdir() if p.is_file() and p.suffix in ['.json','.py']]
        state_file=point/'status.json'
        failed=state_file.exists() and json.loads(state_file.read_text()).get('stage')=='failed_requires_review'
        softmode=point.parent.parent.name=='alpha_Li3N_softmode_GPU_v1'
        leaf=point/('static' if softmode else 'relax')
        if leaf.exists() and ((leaf/'completed.json').exists() or failed):
            selected.extend(p for p in leaf.iterdir() if p.is_file() and p.name not in {'POTCAR','WAVECAR','CHGCAR','CHG'})
        if not selected:continue
        archive=dest/(f'{point.parent.parent.name}_{point.parent.name}_{point.name}_{stamp}.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(set(selected)):z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase='alpha_Li3N' if softmode else ('Li2CO3' if point.parent.parent.name.startswith('carbonate') else 'gamma_Li3PO4'),
            campaign=point.parent.parent.name,point=point.parent.name,kind='DFT_softmode_static_point' if softmode else 'independent_DFT_finite_strain_point',terminal_failure_raw_retained=bool(failed),
            file=archive.name,bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(set(selected))))
    for analysis in sorted(p for name in strain_campaigns for p in (ROOT/'campaigns'/name/'analysis').glob('job_*')):
        if not (analysis/'report.json').exists():continue
        selected=[p for p in analysis.iterdir() if p.suffix in ['.json','.py']]
        archive=dest/(f'{analysis.parent.parent.name}_analysis_{analysis.name}_{stamp}.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in selected:z.write(p,p.relative_to(ROOT))
        softmode=analysis.parent.parent.name=='alpha_Li3N_softmode_GPU_v1'
        summaries.append(dict(phase='alpha_Li3N' if softmode else ('Li2CO3' if analysis.parent.parent.name.startswith('carbonate') else 'gamma_Li3PO4'),
            campaign=analysis.parent.parent.name,kind='DFT_softmode_static_analysis' if softmode else 'independent_DFT_finite_strain_analysis',file=archive.name,
            bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(selected)))
    parity=ROOT/'campaigns/GPU_backend_parity_v1'
    for case in sorted(parity.glob('job_*')) if parity.exists() else []:
        if not (case/'result.json').exists():continue
        selected=[p for p in case.rglob('*') if p.is_file() and p.name not in {'POTCAR','WAVECAR','CHGCAR','CHG'}]
        archive=dest/('GPU_parity_'+case.name+'_'+stamp+'.zip')
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(selected):z.write(p,p.relative_to(ROOT))
        summaries.append(dict(phase=case.name,kind='GPU_backend_numerical_parity',file=archive.name,
            bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(selected)))
    report=dict(created_utc=stamp,job=os.environ['SLURM_JOB_ID'],archives=summaries,
        scope='closed stages and terminal-failure raw; actively writing scientific stages remain on server',
        excluded='POTCAR licensed files; hashes and TITEL retained')
    (dest/'manifest.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--strain-case');parser.add_argument('--point',type=int);parser.add_argument('--source-job',type=int);args=parser.parse_args()
    if args.strain_case:
        if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Allocated archive node required')
        print(json.dumps(archive_closed_strain_point(ROOT,args.strain_case,args.point,args.source_job)))
    else:main()
