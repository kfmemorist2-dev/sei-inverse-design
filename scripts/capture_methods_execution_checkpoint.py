"""Read-only server observations and an explicit registry for this checkpoint."""
from pathlib import Path
from datetime import datetime,timezone
from concurrent.futures import ThreadPoolExecutor
import json
import subprocess

ROOT=Path(__file__).resolve().parents[1]


def main():
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    dest=ROOT/'results/execution_checkpoints'/stamp;dest.mkdir(parents=True)
    v100=['ssh','-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes','compute@<GPU_NODE_V100>']
    jobs=['Li2S_3x3x3_size_GPU_LF_v2_20261105','Li2S_frozen_path_convergence_GPU_v1_20261105',
        'periodic_neutral_DFT_V100_v1_20261105','native_elastic_qualification_V100_v1_20261105',
        'Ag_native_halfstep_QA_V100_v1_20261105','periodic_independent_force_validation_V100_v2_20261105',
        'periodic_DFT_elastic_LiF050_reg0_V100_v1_20261105']
    command='; '.join('cat <V100_ROOT>/sei_inverse_design/queue/'+j+'/status.json' for j in jobs)
    requests=[('main',['ssh','-o','BatchMode=yes','battery-server'],
        'squeue -u hpc_user -o "%.18i %.24j %.10T %.12M %.20R"; sacct -j 194714,194775,194815,194820,194822,194823,194824,194826,194827,194828,194829,194830,194836,194841 --format=JobID,JobName,State,Elapsed -n'),
        ('v100',v100,command+'; cat <V100_ROOT>/sei_inverse_design/queue/V100_DFT_affinity_live_repair_20261105.status.json; ps -p 2492707,2498994,2505265,2508219,2495869 -o pid,etime,comm; /usr/lib/wsl/lib/nvidia-smi --query-gpu=index,uuid,memory.used,utilization.gpu,temperature.gpu --format=csv,noheader'),
        ('p40',['ssh','-o','BatchMode=yes','aiuser@<GPU_NODE_P40>'],
        'cat <P40_ROOT>/sei_inverse_design/queue/Li3N_basal_NEB_P40_v1_20261105/status.json; cat <P40_ROOT>/sei_inverse_design/queue/Li2O_charged_endpoints_P40_v2_20261105/status.json; ps -p 3078786,3086020 -o pid,etime,comm; nvidia-smi --query-gpu=index,uuid,memory.used,utilization.gpu,temperature.gpu --format=csv,noheader; squeue -u aiuser -o "%.15i %.24j %.10T %.12M %.20R"')]
    name,ssh,command=requests[-1]
    requests[-1]=(name,ssh,command+'; cat <P40_ROOT>/sei_inverse_design/queue/Li3N_cross_orbit_endpoints_P40_v1_20261105/status.json; ps -p 3086804 -o pid,etime,stat,comm')
    name,ssh,command=requests[1]
    requests[1]=(name,ssh,command+'; cat <V100_ROOT>/sei_inverse_design/queue/Li3N_basal_frozen_checks_V100_v1_20261105/status.json; ps -p 2514118 -o pid,etime,stat,comm')
    name,ssh,command=requests[2]
    requests[2]=(name,ssh,command+'; cat <P40_ROOT>/sei_inverse_design/queue/Li3N_basal_tight_endpoints_P40_v1_20261105/status.json; cat <P40_ROOT>/sei_inverse_design/queue/Li3N_basal_tight_NEB_P40_v1_20261105/status.json; ps -p 3087566,3087966 -o pid,etime,stat,comm')
    name,ssh,command=requests[2]
    requests[2]=(name,ssh,command+'; cat <P40_ROOT>/sei_inverse_design/queue/AgF_HSE_static_probe_P40_v1_20261105/status.json; ps -p 3088480 -o pid,etime,stat,comm')
    name,ssh,command=requests[1]
    requests[1]=(name,ssh,command+'; cat <V100_ROOT>/sei_inverse_design/queue/Li3N_direct_vertical_endpoints_V100_v1_20261105/status.json; ps -p 2517125 -o pid,etime,stat,comm')
    name,ssh,command=requests[2]
    requests[2]=(name,ssh,command+'; cat <P40_ROOT>/sei_inverse_design/queue/Li2O_charged_NEB_P40_v1_20261105/status.json; ps -p 3089612 -o pid,etime,stat,comm')
    name,ssh,command=requests[2]
    requests[2]=(name,ssh,command+'; cat <P40_ROOT>/sei_inverse_design/queue/Li3N_cross_orbit_NEB_P40_v1_20261105/status.json; cat <P40_ROOT>/sei_inverse_design/queue/AgF_HSE_profile_P40_v1_20261105/status.json; ps -p 3093418 -o pid,etime,stat,comm')
    name,ssh,command=requests[1]
    requests[1]=(name,ssh,command+'; cat <V100_ROOT>/sei_inverse_design/queue/Li2S_size_NEB_V100_v2_20261105/status.json; ps -p 2536595 -o pid,etime,stat,comm')
    name,ssh,command=requests[2]
    requests[2]=(name,ssh,command+'; cat <P40_ROOT>/sei_inverse_design/queue/periodic_kfine_P40_v1_20261105/status.json; ps -p 3093919 -o pid,etime,stat,comm')
    name,ssh,command=requests[1]
    requests[1]=(name,ssh,command+'; cat <V100_ROOT>/sei_inverse_design/queue/LiF_frozen_checks_V100_v1_20261106/status.json; ps -p 2540908 -o pid,etime,stat,comm')
    name,ssh,command=requests[1]
    requests[1]=(name,ssh,command+'; cat <V100_ROOT>/sei_inverse_design/queue/Li3N_refined_chain_frozen_checks_V100_v2_20261106/status.json; ps -p 2542254 -o pid,etime,stat,comm')
    name,ssh,command=requests[0]
    requests[0]=(name,ssh,command+'; sacct -j 194844,194870,194871,194872,194873,194884,194885,194887,194888,194889 --format=JobID,State,ExitCode,Elapsed -n; squeue -h -p gpu -u hpc_user -o "%i|%T"')
    name,ssh,command=requests[2]
    requests[2]=(name,ssh,command+'; cat <P40_ROOT>/sei_inverse_design/queue/LiF_frozen_checks_P40_v1_20261106/status.json; ps -p 3113249 -o pid,etime,stat,comm')
    name,ssh,command=requests[2]
    requests[2]=(name,ssh,command+'; cat <P40_ROOT>/sei_inverse_design/queue/Li3N_direct_vertical_NEB_P40_v1_20261105/status.json; ps -p 3114488 -o pid,etime,stat,comm')
    name,ssh,command=requests[1]
    requests[1]=(name,ssh,command+'; cat <V100_ROOT>/sei_inverse_design/queue/Li2O_frozen_checks_V100_v1_20261106/status.json; ps -p 2567610 -o pid,etime,stat,comm')
    name,ssh,command=requests[0]
    requests[0]=(name,ssh,command+'; sacct -j 194891,194892,194893,194894,194895,194896,194897,194898 --format=JobID,State,ExitCode,Elapsed -n')
    name,ssh,command=requests[0]
    requests[0]=(name,ssh,command+'; squeue -r -j 194842,194901 -o "%i|%T"; sacct -X -j 194901 --format=JobID,State,ExitCode,Elapsed -n')
    name,ssh,command=requests[1]
    requests[1]=(name,ssh,command+'; cat <V100_ROOT>/sei_inverse_design/queue/alpha_Li3N_softmode_precision_V100_v1_20261106/status.json; ps -p 2581724 -o pid,etime,stat,comm')
    name,ssh,command=requests[1]
    requests[1]=(name,ssh,command+'; cat <V100_ROOT>/sei_inverse_design/queue/alpha_softmode_followup_watcher_v1/status.json; ps -p 2583204 -o pid,etime,stat,comm; if test -f <V100_ROOT>/sei_inverse_design/queue/alpha_Li3N_buckling_ionic_relax_V100_v1_20261106/status.json; then cat <V100_ROOT>/sei_inverse_design/queue/alpha_Li3N_buckling_ionic_relax_V100_v1_20261106/status.json; fi')
    def observe(item):
        name,ssh,command=item
        try:
            result=subprocess.run(ssh+[command],capture_output=True,text=True,timeout=30)
            (dest/(name+'.txt')).write_text(result.stdout+'\nSTDERR:\n'+result.stderr,encoding='utf-8')
            observation=dict(host=name,returncode=result.returncode,observation_file=name+'.txt')
            if name=='main':
                observation['GPU_job_states']=[dict(job_id=line.split('|')[0].strip(),state=line.split('|')[1].strip()) for line in result.stdout.splitlines()
                    if len(line.split('|'))==2 and line.split('|')[1].strip() in ['RUNNING','PENDING']]
                unique={r['job_id']:r for r in observation['GPU_job_states']}
                expanded_parents={job.split('_')[0] for job in unique if '_' in job and job.rsplit('_',1)[-1].isdigit()}
                observation['GPU_job_states']=[r for job,r in unique.items() if not ('_[' in job and job.split('_')[0] in expanded_parents)]
            return observation
        except subprocess.TimeoutExpired as exc:
            return dict(host=name,error='Read-only observation timed out; no running job was terminated')
    with ThreadPoolExecutor(max_workers=3) as pool:observations=list(pool.map(observe,requests))
    (dest/'manifest.json').write_text(json.dumps(dict(created_utc=stamp,observations=observations),indent=2))
    registry_path=ROOT/'config/job_registry.json';registry=json.loads(registry_path.read_text())
    registry['checkpoint_bundle_jobs']=sorted(set(registry['checkpoint_bundle_jobs']+[194811,194813,194825,194836,194843,194860,194877]))
    registry.update(LiF_charged_NEB_GPU_job=194815,
        gamma_native_failed_job=194844,gamma_native_failure_evidence='results/gamma_native_failure_194844/analysis.json',
        gamma_finite_strain_capacity_job=194884,gamma_finite_strain_remaining_array=194885,
        gamma_finite_strain_analysis_job=registry.get('gamma_finite_strain_analysis_job',194889),
        Li3P_contact_GPU_reference_current=194887,carbon_contact_GPU_reference_current=194888,
        carbonate_native_continuation_failed=194870,
        Li2O_tighter_geometry_GPU_current=194891,
        Li3N_direct_vertical_NEB_current='Li3N_direct_vertical_NEB_P40_v1_20261105',
        Li3N_basal_tight_completed_raw_audit='results/Li3N_basal_tight_NEB_P40_v1/audit.json',
        Li3N_refined_endpoint_force_checked_chain='results/Li3N_refined_endpoint_chain_v1/analysis.json',
        Li3N_force_checked_pilot_barrier_eV=.00923491,
        Li3N_refined_chain_frozen_checks='Li3N_refined_chain_frozen_checks_V100_v2_20261106',
        LiF_charged_NEB_GPU_completed_and_raw_audited=194815,
        LiF_charged_NEB_raw_audit='results/LiF_NEB_GPU_194815/audit.json',
        LiF_pilot_barrier_eV=.65737338,
        LiF_frozen_GPU_checks_current='LiF_frozen_checks_P40_v1_20261106',
        Li3P_contact_GPU_reference_array=194871,
        carbon_contact_GPU_reference_array=194872,
        strict_seed_geometry_GPU_array=194873,
        strict_seed_geometry_GPU_phase_order=['Li2O','Li3N','Ag2S'],
        Li_contact_witness_v2_completed_analysis=194874,
        Li_contact_witness_v2_evidence='results/Li_contact_witnesses_v2/job_194874/report.json',
        beta_Li3N_GPU_native_raw_audit='results/beta_Li3N_native_GPU_raw_audit_v1/analysis.json',
        dedicated_Li2S_size_NEB_current='Li2S_size_NEB_V100_v2_20261105',
        dedicated_periodic_dense_k_recovery='periodic_kfine_P40_v1_20261105',
        dedicated_periodic_DFT_failed_stage='kfine1250_exit139_near16GB_preserved',
        latest_completed_main_bundle=(int(json.loads((ROOT/'results/server_bundles/manifest.json').read_text())['job'])
            if (ROOT/'results/server_bundles/manifest.json').exists() else registry.get('latest_completed_main_bundle')),
        remaining_transport_GPU_array_parallel_limit=3,
        carbonate_strict_GPU_native_QA_job=194870,
        Li3N_cross_orbit_NEB_current='Li3N_cross_orbit_NEB_P40_v1_20261105',
        AgF_HSE_profiling_current='AgF_HSE_profile_P40_v1_20261105',
        other_project_main_GPU_held=['193649_0','193649_1','193694_2','193694_3'],
        resource_preemption_receipt='results/resource_priority_preemption_v1/job_194852.json',
        Li3N_charged_NEB_GPU_job=194826,
        registry_GPU_LF_retry_array=194822,
        matched_adhesion_GPU_LF_retry_array=194823,
        polymorph_GPU_LF_revision_array=194824,
        failed_GPU_input_launch_checkpoint_job=194821,
        failed_input_read_GPU_attempts_preserved=['194787_4','194787_5','194797_0','194797_1','194797_2','194799_0','194799_1'],
        periodic_neutral_DFT_query_GPU_array=194820,
        dedicated_Li2S_frozen_path_GPU_current='Li2S_frozen_path_convergence_GPU_v1_20261105',
        dedicated_V100_periodic_DFT_parity_accepted=True,
        dedicated_V100_periodic_DFT_binary_sha256='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2',
        dedicated_Li2S_size_GPU_current='Li2S_3x3x3_size_GPU_LF_v2_20261105',
        dedicated_Li2S_size_input_failure_preserved='Li2S_3x3x3_size_GPU_v1_20261105',
        elastic_QA_array_parents=[194714],
        dedicated_periodic_binary_elastic_current=[],
        dedicated_periodic_binary_elastic_first_pass_completed=['binary_periodic_Cij_shard0_v1_20261105','binary_periodic_Cij_shard1_v1_20261105','binary_periodic_Cij_shard2_UUID_v3_20261105'],
        dedicated_periodic_binary_elastic_continuations_completed=['binary_periodic_shard1_continue_v2_20261105','periodic_binary_tight_Cij_v3_20261105'],
        dedicated_periodic_DFT_current='periodic_DFT_elastic_LiF050_reg0_V100_v1_20261105',
        dedicated_neutral_periodic_DFT_completed='periodic_neutral_DFT_V100_v1_20261105',
        dedicated_neutral_periodic_DFT_validation_frames=3,
        dedicated_GPU_force_validation_v2_completed='periodic_independent_force_validation_V100_v2_20261105',
        dedicated_native_elastic_qualification_completed='native_elastic_qualification_V100_v1_20261105',
        dedicated_native_elastic_qualification_accepted=True,
        dedicated_Ag_reference_halfstep_QA_current='Ag_native_halfstep_QA_V100_v1_20261105',
        beta_Li3N_GPU_relax_and_native_QA_continuation_job=194841,
        dedicated_Li3N_NEB_current='Li3N_basal_tight_NEB_P40_v1_20261105',
        dedicated_Li3N_cross_orbit_endpoints_current='Li3N_cross_orbit_endpoints_P40_v1_20261105',
        dedicated_Li3N_basal_NEB_completed='Li3N_basal_NEB_P40_v1_20261105',
        dedicated_Li3N_basal_tight_NEB_current='Li3N_basal_tight_NEB_P40_v1_20261105',
        dedicated_Li3N_basal_frozen_checks_current='Li3N_basal_frozen_checks_V100_v1_20261105',
        dedicated_Li3N_basal_tight_endpoints_current='Li3N_basal_tight_endpoints_P40_v1_20261105',
        gamma_Li3PO4_native_GPU_QA_job=194844,
        AgF_HSE_static_GPU_experimental_current='AgF_HSE_static_probe_P40_v1_20261105',
        AgF_HSE_GPU_force_or_native_certification=False,
        Li3N_adaptive_direct_vertical_endpoints='Li3N_direct_vertical_endpoints_V100_v1_20261105',
        Li2O_charged_NEB_current='Li2O_charged_NEB_P40_v1_20261105',
        main_native_GPU_verified_host='gpu03',
        main_native_GPU_verified_binary_sha256='78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698',
        main_native_GPU_evidence='results/native_GPU_elastic_main_gpu03_v1/analysis.json',
        stronger_periodic_frozen_reference='results/periodic_DFT_elastic_v1_reference/analysis.json',
        dedicated_Li2O_charged_endpoints_current='Li2O_charged_endpoints_P40_v2_20261105',
        dedicated_Li2O_preflight_failure_preserved='Li2O_charged_endpoints_P40_v1_20261105',
        source_pending_GPU_jobs_migrated_without_duplicate=[194820,194826],
        P40_periodic_DFT_parity_completed='P40_periodic_DFT_parity_aux_v3_20261105',
        P40_periodic_DFT_parity_accepted=json.loads((ROOT/'results/GPU_backend_diagnostics/P40_periodic_DFT_approved.json').read_text())['accepted'],
        private_PAW_package_job=194827,private_PAW_transfer_jobs=[194828,194830],P40_aux_patch_transfer_job=194829,
        V100_DFT_live_affinity_repair='results/GPU_backend_diagnostics/V100_DFT_affinity_live_repair_20261105.jsonl',
        Ag_reference_elastic_QA_missing=True,
        Ag_reference_elastic_QA_status='actual_GPU_halfstep_running_no_final_acceptance_yet',
        latest_readonly_execution_snapshot=str(dest.relative_to(ROOT)),
        note='Goal active. Live job states are in the dated observation files; registry names are submission identities, not proof of current liveness. No production transport or best ratio admitted. Dedicated background GPU queues authorized; main all Slurm. Other-project main GPU/CPU preemption explicitly user-authorized, while preserving this project science.')
    registry_path.write_text(json.dumps(registry,indent=2))
    hosts_path=ROOT/'config/compute_hosts.json';hosts=json.loads(hosts_path.read_text())
    hosts['execution_updated_utc']=datetime.now(timezone.utc).isoformat()
    hosts['latest_user_authorization']='New scientific calculations must use actual GPUs. Main compute uses Slurm; dedicated V100/P40 background queues authorized. This project has highest priority; user explicitly permits stopping other-project GPU and CPU jobs including main server. Preserve this project science and recoverable source artifacts.'
    for host in hosts['hosts']:
        if host['host']=='<MAIN_HPC_HOST>':
            host.update(state='GPU_science_running_or_queued_see_dated_snapshot_for_exact_liveness',
                GPU_running_or_pending_jobs=next((r.get('GPU_job_states') for r in observations if r['host']=='main'),None),
                pending_jobs_migrated=[194820,194826],
                original_failed_GPU_launches_preserved=[194797,194799])
        elif host['host']=='<GPU_NODE_V100>':
            host.update(state='Actual_GPU_queue_state_in_dated_snapshot',
                CPU_support_affinity='GPU0 allowed logical CPUs0..3; GPU1 4..7; GPU2 8..11; actual worker masks stored in provenance',
                periodic_DFT_approval='results/GPU_backend_diagnostics/V100_periodic_DFT_approved.json')
        elif host['host']=='<GPU_NODE_P40>':
            host.update(state='Actual_GPU_queue_state_in_dated_snapshot',
                periodic_DFT_approval='results/GPU_backend_diagnostics/P40_periodic_DFT_approved.json',
                scheduler='user_authorized_background_queue_and_observed_Slurm',
                same_project_Slurm_jobs_18_and_30_preserved_until_they_completed=True,
                CUDA_device_binding_policy='NVIDIA_UUID_not_unverified_numeric_ordinal')
    hosts_path.write_text(json.dumps(hosts,indent=2))
    print(json.dumps(dict(snapshot=str(dest.relative_to(ROOT)),observations=observations),indent=2))


if __name__=='__main__':main()
