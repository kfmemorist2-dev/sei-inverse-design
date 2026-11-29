"""Stream allocated-node runtime directly to private hosts, never to local disk."""
from pathlib import Path
import argparse
import json
import shlex
import subprocess
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser();p.add_argument('--source-job',required=True)
    p.add_argument('--host-kind',choices=['v100','p40'],required=True);args=p.parse_args()
    if not args.source_job.isdecimal():raise ValueError('Explicit source Slurm job ID required')
    control=['ssh','-o','BatchMode=yes','battery-server']
    live=subprocess.check_output(control+['squeue -h -j '+args.source_job+' -o %T'],text=True).strip()
    if live!='RUNNING':raise RuntimeError('Source transfer allocation is not live')
    report=json.loads(subprocess.check_output(control+['cat <HPC_ROOT>/sei_inverse_design/reports/portable_VASP_transfer_status.json'],text=True))
    if report['stage']!='ready_for_allocated_transfer' or str(report['job_id'])!=args.source_job:raise ValueError('Source package not ready in this allocation')
    if args.host_kind=='v100':
        ssh=['ssh','-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes','compute@<GPU_NODE_V100>']
        project='<V100_ROOT>/sei_inverse_design';py='/usr/bin/python3'
    else:
        ssh=['ssh','-o','BatchMode=yes','aiuser@<GPU_NODE_P40>'];project='<P40_ROOT>/sei_inverse_design';py='/usr/bin/python3'
    archive=project+'/runtime/private_DFT_runtime_v1.tar.gz'
    check=subprocess.run(ssh+['test ! -e '+shlex.quote(archive)+' && test ! -e '+shlex.quote(archive+'.part')],capture_output=True,text=True)
    if check.returncode:raise RuntimeError('Destination archive already exists; inspect rather than overwrite')
    out=ROOT/'results/GPU_backend_diagnostics'/('private_transfer_'+args.host_kind);out.mkdir(exist_ok=False)
    step='srun --jobid='+args.source_job+' --overlap --ntasks=1 --cpus-per-task=1 --mpi=none '
    subprocess.run(control+[step+'chmod 700 <HPC_ROOT>/sei_inverse_design/runtime/portable_VASP_private_v1'],check=True)
    # Popen connects native binary pipes without PowerShell text conversion or
    # any local copy of the licensed executable, PAWs or vendor libraries.
    with (out/'source.stderr.txt').open('wb') as source_log,(out/'destination.stderr.txt').open('wb') as dest_log:
        source=subprocess.Popen(control+[step+'cat -- '+shlex.quote(report['archive'])],stdout=subprocess.PIPE,stderr=source_log)
        destination=subprocess.Popen(ssh+['umask 077; cat > '+shlex.quote(archive+'.part')],stdin=source.stdout,stdout=subprocess.DEVNULL,stderr=dest_log)
        source.stdout.close()
        dest_code=destination.wait();source_code=source.wait()
    if source_code or dest_code:raise RuntimeError('Private native-pipe transfer failed; preserve partial archive and diagnose')
    subprocess.run(ssh+['test ! -e '+shlex.quote(archive)+' && mv -- '+shlex.quote(archive+'.part')+' '+shlex.quote(archive)],check=True)
    command=[py,project+'/scripts/import_private_DFT_runtime.py','--project',project,'--archive',archive,'--sha256',report['archive_sha256']]
    imported=json.loads(subprocess.check_output(ssh+[shlex.join(command)],text=True))
    receipt=dict(host_kind=args.host_kind,source_allocation=args.source_job,created_utc=datetime.now(timezone.utc).isoformat(),
        source_archive_bytes=report['archive_bytes'],source_archive_sha256=report['archive_sha256'],imported=imported,
        licensed_payload_stored_on_local_filesystem=False,licensed_payload_uploaded_to_cloud=False,actual_GPU_parity_accepted=False)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))


if __name__=='__main__':main()
