"""Collect only enumerated, closed scientific artifacts with server SHA verification."""
from pathlib import Path
import argparse
from datetime import datetime,timezone
import hashlib
import json
import shlex
import subprocess

ROOT=Path(__file__).resolve().parents[1]


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--job',action='append',default=[])
    args=parser.parse_args()
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    dest=ROOT/'results/dedicated_checkpoints'/stamp;dest.mkdir(parents=True)
    keys=['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes']
    hosts=[('v100','compute@<GPU_NODE_V100>','<V100_ROOT>/sei_inverse_design',keys,
        ['Li2S_3x3x3_size_GPU_LF_v2_20261105','Li2S_frozen_path_convergence_GPU_v1_20261105',
         'periodic_neutral_DFT_V100_v1_20261105','native_elastic_qualification_V100_v1_20261105',
         'Ag_native_halfstep_QA_V100_v1_20261105','periodic_independent_force_validation_V100_v2_20261105',
         'periodic_DFT_elastic_LiF050_reg0_V100_v1_20261105','Li3N_basal_frozen_checks_V100_v1_20261105',
         'Li3N_direct_vertical_endpoints_V100_v1_20261105','Li2S_size_NEB_V100_v2_20261105','LiF_frozen_checks_V100_v1_20261106',
         'Li3N_refined_chain_frozen_checks_V100_v2_20261106','Li2O_frozen_checks_V100_v1_20261106',
         'alpha_Li3N_softmode_precision_V100_v1_20261106']),
        ('p40','aiuser@<GPU_NODE_P40>','<P40_ROOT>/sei_inverse_design',[],
         ['Li3N_basal_NEB_P40_v1_20261105','Li2O_charged_endpoints_P40_v2_20261105',
          'Li3N_cross_orbit_endpoints_P40_v1_20261105','Li3N_basal_tight_NEB_P40_v1_20261105',
          'Li3N_basal_tight_endpoints_P40_v1_20261105','AgF_HSE_static_probe_P40_v1_20261105',
          'Li2O_charged_NEB_P40_v1_20261105','Li3N_cross_orbit_NEB_P40_v1_20261105',
          'AgF_HSE_profile_P40_v1_20261105','periodic_kfine_P40_v1_20261105'])]
    hosts[-1][-1].append('LiF_frozen_checks_P40_v1_20261106')
    hosts[-1][-1].append('Li3N_direct_vertical_NEB_P40_v1_20261105')
    hosts[-1][-1].append('Li3N_direct_vertical_frozen_checks_P40_v1_20261106')
    hosts[-1][-1].append('Li2O_strict_parent_endpoints_P40_v1_20261106')
    hosts[-1][-1].append('LiF_symmetry_generators_P40_v1_20261107')
    hosts[-1][-1].extend(['Li2O_strict_parent_NEB_P40_v1_20261107',
        'Li3N_cross_endpoint_refinement_P40_v1_20261107',
        'beta_Li3N_charged_capacity_P40_v1_20261107'])
    hosts[-1][-1].append('Li3N_refined_endpoint_direction_probe_P40_v1_20261107')
    hosts[-1][-1].append('Li3N_escape_negative_endpoint_P40_v1_20261107')
    hosts[-1][-1].append('beta_Li3N_charged_precision_controls_P40_v1_20261107')
    hosts[-1][-1].append('LiF_tight_endpoints_P40_v1_20261107')
    hosts[-1][-1].append('Li2O_strict_parent_frozen_checks_P40_v2_20261107')
    hosts[-1][-1].extend(['beta_Li3N_charged_initial_relax_P40_v1_20261107','beta_Li3N_charged_final_relax_P40_v1_20261108'])
    hosts[-1][-1].append('Li2O_strict_parent_generators_P40_v1_20261107')
    hosts[-1][-1].append('LiF_tight_seeded_NEB_P40_v1_20261107')
    hosts[-1][-1].append('AgF_HSE_nonzero_force_P40_v1_20261108')
    hosts[-1][-1].append('AgF_HSE_energy_gradient_P40_v1_20261109')
    hosts[0][-1].append('alpha_Li3N_buckling_ionic_relax_V100_v1_20261106')
    hosts[0][-1].append('Li2S_size_frozen_checks_V100_v1_20261107')
    hosts[0][-1].append('Li2S_size_remaining_V100_v2_20261108')
    hosts[0][-1].append('Li3N_escaped_direction_probe_V100_v1_20261108')
    hosts[0][-1].append('LiF_tight_path_frozen_checks_V100_v1_20261108')
    hosts[0][-1].extend(['alpha_Li3N_buckling_restart_V100_v2_20261108','Ag_native_halfstep_restart_V100_v2_20261108'])
    gamma_capacity = 'gamma_Li3PO4_charged_capacity_V100_v1_20261109'
    if gamma_capacity in args.job:
        hosts[0][-1].append(gamma_capacity)
    reports=[]
    for kind,host,project,options,jobs in hosts:
        for job in jobs:
            if args.job and job not in args.job:continue
            command=shlex.join(['/usr/bin/python3',project+'/scripts/archive_dedicated_scientific_checkpoint.py','--project',project,'--job',job])
            report=json.loads(subprocess.check_output(['ssh',*options,'-o','BatchMode=yes',host,command],text=True))
            if not report['archive'].startswith(project+'/queue/'+job+'_checkpoint_') or not report['archive'].endswith('.zip'):
                raise ValueError('Unexpected scientific checkpoint path')
            path=dest/(kind+'_'+Path(report['archive']).name)
            subprocess.run(['scp',*options,host+':'+report['archive'],str(path)],check=True)
            if path.stat().st_size!=report['bytes'] or hashlib.sha256(path.read_bytes()).hexdigest()!=report['sha256']:
                raise ValueError('Scientific checkpoint transfer differs')
            report.update(local_file=path.name,host_kind=kind);reports.append(report)
            (dest/'manifest.json').write_text(json.dumps(dict(created_utc=stamp,checkpoints=reports),indent=2))
    if not reports:raise ValueError('No enumerated scientific job selected')
    print('Collected and SHA verified',len(reports),'dedicated scientific checkpoints in',str(dest.relative_to(ROOT)))


if __name__=='__main__':main()
