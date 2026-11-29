"""Stream a Slurm-hosted private runtime via SSH tunnel to a private host."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import http.client
import json
import re
import shlex
import socket
import subprocess
import time

ROOT=Path(__file__).resolve().parents[1]

def main():
    p=argparse.ArgumentParser();p.add_argument('--host-kind',choices=['v100','p40'],required=True)
    p.add_argument('--server-report',default='portable_VASP_server_status.json')
    p.add_argument('--archive-name',default='private_DFT_runtime_v1.tar.gz')
    p.add_argument('--import-mode',choices=['runtime','patch','paw'],default='runtime');args=p.parse_args()
    if not all(re.fullmatch(r'[A-Za-z0-9_.-]+',x) for x in [args.server_report,args.archive_name]):raise ValueError('Unsafe transfer names')
    control=['ssh','-o','BatchMode=yes','battery-server']
    report=json.loads(subprocess.check_output(control+['cat <HPC_ROOT>/sei_inverse_design/reports/'+args.server_report],text=True))
    live=subprocess.check_output(control+['squeue -h -j '+str(report['job_id'])+' -o %T'],text=True).strip()
    if live!='RUNNING' or report['stage']!='serving_inside_Slurm_allocation':raise RuntimeError('No live Slurm file server')
    if not re.fullmatch(r'[A-Za-z0-9_.-]+',report['host']):raise ValueError('Invalid compute hostname')
    token=subprocess.check_output(control+['cat '+shlex.quote(report['bearer_token_file'])],text=True).strip()
    if args.host_kind=='v100':
        ssh=['ssh','-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes','compute@<GPU_NODE_V100>']
        project='<V100_ROOT>/sei_inverse_design'
    else:
        ssh=['ssh','-o','BatchMode=yes','aiuser@<GPU_NODE_P40>'];project='<P40_ROOT>/sei_inverse_design'
    archive=project+'/runtime/'+args.archive_name
    if subprocess.run(ssh+['test ! -e '+shlex.quote(archive)+' && test ! -e '+shlex.quote(archive+'.part')]).returncode:
        raise RuntimeError('Destination private archive already exists; inspect before retry')
    out=ROOT/'results/GPU_backend_diagnostics'/('private_HTTP_transfer_'+args.host_kind+'_'+args.import_mode);out.mkdir(exist_ok=False)
    probe=socket.socket();probe.bind(('127.0.0.1',0));port=probe.getsockname()[1];probe.close()
    forwarding=f'127.0.0.1:{port}:{report["host"]}:{report["port"]}'
    tunnel=None;destination=None;connection=None
    try:
        with (out/'tunnel.stderr.txt').open('wb') as tunnel_log,(out/'destination.stderr.txt').open('wb') as dest_log:
            tunnel=subprocess.Popen(['ssh','-o','BatchMode=yes','-o','ExitOnForwardFailure=yes','-N','-L',forwarding,'battery-server'],
                stdout=subprocess.DEVNULL,stderr=tunnel_log,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
            for i in range(40):
                if tunnel.poll() is not None:raise RuntimeError('SSH compute-node tunnel stopped')
                try:
                    test=socket.create_connection(('127.0.0.1',port),timeout=.5);test.close();break
                except OSError:time.sleep(.25)
            connection=http.client.HTTPConnection('127.0.0.1',port,timeout=180)
            connection.request('GET','/private_runtime.tar.gz',headers={'Authorization':'Bearer '+token})
            response=connection.getresponse()
            if response.status!=200 or int(response.getheader('Content-Length'))!=report['archive_bytes']:
                raise RuntimeError('Authenticated Slurm archive response failed')
            destination=subprocess.Popen(ssh+['umask 077; cat > '+shlex.quote(archive+'.part')],stdin=subprocess.PIPE,
                stdout=subprocess.DEVNULL,stderr=dest_log)
            transferred=0
            while True:
                block=response.read(8*1024*1024)
                if not block:break
                destination.stdin.write(block);transferred+=len(block)
            destination.stdin.close()
            if destination.wait()!=0 or transferred!=report['archive_bytes']:raise RuntimeError('Incomplete private runtime transfer')
        subprocess.run(ssh+['test ! -e '+shlex.quote(archive)+' && mv -- '+shlex.quote(archive+'.part')+' '+shlex.quote(archive)],check=True)
        importer=dict(runtime='import_private_DFT_runtime.py',patch='import_private_DFT_patch.py',paw='import_private_DFT_PAW.py')[args.import_mode]
        command=['/usr/bin/python3',project+'/scripts/'+importer,'--project',project,'--archive',archive,'--sha256',report['archive_sha256']]
        imported=json.loads(subprocess.check_output(ssh+[shlex.join(command)],text=True))
        receipt=dict(host_kind=args.host_kind,source_Slurm_job=report['job_id'],source_compute_host=report['host'],
            created_utc=datetime.now(timezone.utc).isoformat(),archive_bytes=transferred,archive_sha256=report['archive_sha256'],
            imported=imported,licensed_payload_written_to_local_disk=False,licensed_payload_uploaded_to_cloud=False,
            actual_GPU_parity_accepted=False)
        (out/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
    finally:
        if connection:connection.close()
        if destination and destination.poll() is None:
            destination.terminate();destination.wait()
        if tunnel and tunnel.poll() is None:
            tunnel.terminate();tunnel.wait()

if __name__=='__main__':main()
