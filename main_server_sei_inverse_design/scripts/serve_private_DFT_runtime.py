"""Authenticated file serving entirely inside a Slurm compute allocation."""
from pathlib import Path
from http.server import HTTPServer,BaseHTTPRequestHandler
import hmac
import json
import os
import secrets
import shutil
import socket
import argparse

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm serving allocation required')
    parser=argparse.ArgumentParser()
    parser.add_argument('--descriptor',type=Path,default=ROOT/'reports/portable_VASP_transfer_status.json')
    parser.add_argument('--report-name',default='portable_VASP_server_status.json')
    parser.add_argument('--ack-name',default='TRANSFER_ACK');args=parser.parse_args()
    if Path(args.report_name).name!=args.report_name:raise ValueError('Report must be filename')
    if Path(args.ack_name).name!=args.ack_name:raise ValueError('Acknowledgment must be filename')
    report=json.loads(args.descriptor.read_text())
    work=Path(report['archive']).parent;work.chmod(0o700)
    if report['stage']!='ready_for_allocated_transfer':raise ValueError('Private package not ready')
    archive=Path(report['archive']);token=secrets.token_urlsafe(32)
    token_path=work/'transfer_token';token_path.write_text(token);token_path.chmod(0o600)
    class Handler(BaseHTTPRequestHandler):
        def log_message(self,*args):pass
        def do_GET(self):
            if self.path!='/private_runtime.tar.gz' or not hmac.compare_digest(self.headers.get('Authorization',''),'Bearer '+token):
                self.send_error(403);return
            self.send_response(200);self.send_header('Content-Type','application/octet-stream')
            self.send_header('Content-Length',str(archive.stat().st_size));self.end_headers()
            with archive.open('rb') as source:shutil.copyfileobj(source,self.wfile,8*1024*1024)
    server=HTTPServer(('0.0.0.0',0),Handler);server.timeout=5
    state=dict(stage='serving_inside_Slurm_allocation',job_id=os.environ['SLURM_JOB_ID'],
        host=socket.gethostname(),port=server.server_address[1],archive=report['archive'],
        archive_bytes=report['archive_bytes'],archive_sha256=report['archive_sha256'],
        bearer_token_file=str(token_path),token_exported_in_report=False,transfer_ack_file=str(work/args.ack_name),
        policy='SSH tunnel to compute-host port; no large file is read or parsed on login node')
    (ROOT/'reports'/args.report_name).write_text(json.dumps(state,indent=2))
    while not (work/args.ack_name).exists():server.handle_request()
    server.server_close();state['stage']='private_transfers_acknowledged'
    (ROOT/'reports'/args.report_name).write_text(json.dumps(state,indent=2))

if __name__=='__main__':main()
