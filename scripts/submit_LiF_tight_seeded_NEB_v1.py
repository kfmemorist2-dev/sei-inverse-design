"""Launch one approved GPU-only background worker on the dedicated P40 queue."""
from pathlib import Path
from datetime import datetime,timezone
import ast,hashlib,json,re,subprocess,tempfile

ROOT=Path(__file__).resolve().parents[1]
HOST='aiuser@<GPU_NODE_P40>';REMOTE='<P40_ROOT>/sei_inverse_design'
JOB='LiF_tight_seeded_NEB_P40_v1_20261107'
def sha(data):return hashlib.sha256(data).hexdigest()
def ssh(command):return subprocess.check_output(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12',HOST,command],text=True)

def main():
    receipt_path=ROOT/'results/LiF_tight_seeded_NEB_submission_v1.json'
    if receipt_path.exists():raise ValueError('Existing live handle must be checked; do not launch a duplicate')
    package=ROOT/'deployment/LiF_tight_seeded_NEB_P40_v1';manifest=(package/'manifest.json').read_bytes();config=json.loads(manifest)
    for name,digest in config['files'].items():
        if sha((package/name).read_bytes())!=digest:raise ValueError('Frozen seeded NEB package differs')
    ast.parse((package/'queue_dedicated_seeded_pair_NEB_v1.py').read_bytes())
    if config['EDIFF_eV']!=1e-9 or config['climb_force_limit_eV_A']!=.01 or config['metadata']['NELECT']!=268 or config['metadata']['charge_e']!=-1 or config['metadata']['atoms']!=53:raise ValueError('Tight LiF numerical contract differs')
    audit=json.loads((package/'audit.json').read_bytes())
    if not audit['ready_for_pilot_NEB'] or abs(audit['signed_final_minus_initial_eV'])>.0005 or max(v['max_force_eV_A'] for v in audit['endpoints'].values())>.0005:raise ValueError('Actual paired endpoint audit not accepted')
    alias='queue_LiF_tight_seeded_NEB_v1.py'
    observed=ssh(f'test ! -e {REMOTE}/deployment/{package.name} && test ! -e {REMOTE}/queue/{JOB} && test ! -e {REMOTE}/scripts/{alias} && squeue -h -o "%i %u %T %j"')
    if observed.strip():raise ValueError('Dedicated Slurm reservation requires inspection')
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(package),HOST+':'+REMOTE+'/deployment/'],check=True)
    worker=package/'queue_dedicated_seeded_pair_NEB_v1.py'
    subprocess.run(['scp','-o','BatchMode=yes',str(worker),HOST+':'+REMOTE+'/scripts/'+alias],check=True)
    with tempfile.TemporaryDirectory() as tmp:
        for source,expected in [(f'deployment/{package.name}/manifest.json',sha(manifest)),('scripts/'+alias,sha(worker.read_bytes()))]:
            target=Path(tmp)/Path(source).name;subprocess.run(['scp','-o','BatchMode=yes',HOST+':'+REMOTE+'/'+source,str(target)],check=True)
            if sha(target.read_bytes())!=expected:raise ValueError('Remote frozen manifest/worker readback differs')
    seedsha=config['files']['source_closed_path.traj']
    command=f'cd {REMOTE} || exit 2\nnohup runtime/p40_CPU_portable_v1_20261105/bin/python scripts/{alias} --project {REMOTE} --job {JOB} --package {package.name} --host-kind p40 --gpu 1 --ediff 1e-9 --climb-fmax .01 --seed-trajectory source_closed_path.traj --seed-sha256 {seedsha} > queue/{JOB}.launcher.log 2>&1 < /dev/null &\nprintf "%s\\n" "$!"\n'
    value=ssh(command).strip()
    if not re.fullmatch(r'[1-9][0-9]*',value):raise ValueError('Unexpected launch output; inspect actual queue before retry')
    receipt=dict(job=JOB,controller_pid=int(value),GPU=1,package=package.relative_to(ROOT).as_posix(),
                 package_manifest_sha256=sha(manifest),worker_sha256=sha(worker.read_bytes()),source_trajectory_sha256=seedsha,
                 actual_endpoint_audits=audit['endpoints'],EDIFF_eV=1e-9,climb_force_limit_eV_A=.01,
                 old_energies_and_forces_reused=False,old_barrier_replaced=False,CPU_scientific_fallback=False,
                 full_Hessian_verified=False,production_transport_admitted=False,utc=datetime.now(timezone.utc).isoformat())
    receipt_path.write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(dict(job=JOB,controller_pid=int(value),GPU=1,EDIFF_eV=1e-9,climb_force_limit_eV_A=.01)))

if __name__=='__main__':main()
