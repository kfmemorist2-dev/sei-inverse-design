"""Execute the user's dedicated-host priority override; never run on main HPC.

Targets only this account's identified sei_field_programming compute workers.
No data deletion, no process-group signalling, no infrastructure shutdown.
"""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import json
import os
import signal
import socket
import subprocess
import time
import zipfile

def process_record(pid,other):
    proc=Path('/proc')/str(pid)
    try:
        if proc.stat().st_uid!=os.getuid():return None
        args=[s.decode(errors='replace') for s in (proc/'cmdline').read_bytes().split(b'\0') if s]
        if not args or not any('coupled_' in a or 'p4_constp_' in a for a in args):return None
        cwd=(proc/'cwd').resolve()
        if not (str(cwd).startswith(str(other)+'/') or args[0].startswith(str(other)+'/')):return None
        stat=(proc/'stat').read_text();tail=stat[stat.rfind(')')+2:].split()
        if tail[0]=='Z':return None
        safe_env={}
        for field in (proc/'environ').read_bytes().split(b'\0'):
            key,_,value=field.partition(b'=')
            if key.decode(errors='replace') in ['P4_LABEL','P4_RESUME_SEGMENT','P4_STEPS','P4_SEED','P4_INITIAL_TRAJ','SEI_ROOT']:
                safe_env[key.decode()]=value.decode(errors='replace')
        label=args[args.index('--label')+1] if '--label' in args else safe_env.get('P4_LABEL')
        checkpoints=[]
        if label:
            folder=other/'reproducibility/11_second_system/hu2025_lipf6_ec/06_runs'/label
            if folder.resolve().is_relative_to(other):
                files=sorted((p for p in folder.glob('*.npz') if time.time()-p.stat().st_mtime>5),key=lambda p:p.stat().st_mtime,reverse=True)[:3]
                checkpoints=[dict(path=str(p),bytes=p.stat().st_size,mtime=p.stat().st_mtime,
                    zip_container_closed=zipfile.is_zipfile(p)) for p in files]
        return dict(pid=pid,args=args,cwd=str(cwd),start_ticks=tail[19],safe_resume_environment=safe_env,
            checkpoints=checkpoints,state=tail[0])
    except (OSError,ValueError,IndexError):return None

def main():
    p=argparse.ArgumentParser();p.add_argument('--host-kind',choices=['v100','p40'],required=True)
    p.add_argument('--project',type=Path,required=True);p.add_argument('--execute',action='store_true');args=p.parse_args()
    expected='VEEKE002' if args.host_kind=='v100' else 'aiserver'
    if socket.gethostname()!=expected:raise RuntimeError('Dedicated-host guard failed; main-server cancellation forbidden')
    other=Path.home()/'sei_field_programming'
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    out=args.project/'priority_history'/stamp;out.mkdir(parents=True,exist_ok=False)
    targets=[]
    for candidate in Path('/proc').iterdir():
        if candidate.name.isdigit():
            row=process_record(int(candidate.name),other)
            if row:targets.append(row)
    units=['p4-constp-300ps-r1-constq-fixed.service'] if args.host_kind=='v100' else ['sei-p40-q6666-20261022.service','sei-p40-q7777-20261022.service']
    service_state=subprocess.run(['systemctl','--user','show',*units,'-p','MainPID','-p','ExecStart','-p','Restart','-p','KillMode','-p','ActiveState'],capture_output=True,text=True)
    (out/'services_before.txt').write_text(service_state.stdout)
    cron=subprocess.run(['crontab','-l'],capture_output=True,text=True)
    if cron.returncode==0:(out/'crontab_before.txt').write_text(cron.stdout)
    report=dict(host=expected,created_utc=stamp,user_authorization='SEI inverse design highest priority on V100/P40; other tasks may be cancelled; never cancel main server jobs',
        targets=targets,units=units,execute=args.execute,data_deleted=False)
    (out/'before.json').write_text(json.dumps(report,indent=2))
    if not args.execute:
        print(json.dumps(dict(snapshot=str(out),targets=len(targets),execute=False)));return
    # Prevent the known old-project dispatcher from relaunching its CPU workers.
    if cron.returncode==0:
        dispatcher='<P40_SERVER_ROOT>/p40_gate_20261020.sh' if args.host_kind=='p40' else '<V100_SERVER_ROOT>/v100_gate_20261020.sh'
        lines=cron.stdout.splitlines();disabled=[]
        for i,line in enumerate(lines):
            if not line.lstrip().startswith('#') and dispatcher in line:
                disabled.append(line);lines[i]='# Disabled for sei_inverse_design priority '+stamp+': '+line
        if disabled:
            subprocess.run(['crontab','-'],input='\n'.join(lines)+'\n',text=True,check=True)
        report['disabled_cron_lines']=disabled
    subprocess.run(['systemctl','--user','stop','--no-block',*units],check=True)
    if args.host_kind=='v100':
        report['disable_service_returncode']=subprocess.run(['systemctl','--user','disable',units[0]],capture_output=True,text=True).returncode
    for row in targets:
        current=process_record(row['pid'],other)
        if current and current['start_ticks']==row['start_ticks']:
            try:os.kill(row['pid'],signal.SIGTERM)
            except ProcessLookupError:pass
    deadline=time.monotonic()+15
    while time.monotonic()<deadline and any(process_record(row['pid'],other) for row in targets):time.sleep(.5)
    forced=[]
    for row in targets:
        current=process_record(row['pid'],other)
        if current and current['start_ticks']==row['start_ticks']:
            os.kill(row['pid'],signal.SIGKILL);forced.append(row['pid'])
    report.update(forced_kill_pids=forced,remaining_identified_workers=[row['pid'] for row in targets if process_record(row['pid'],other)],
        finished_utc=datetime.now(timezone.utc).isoformat())
    (out/'result.json').write_text(json.dumps(report,indent=2))
    # Shared, explicit resource note for subsequent operators; no auto-kill daemon.
    (other/'COMPUTE_PRIORITY_OVERRIDE.md').write_text('User instruction '+stamp+': sei_inverse_design has highest priority on this dedicated host. Existing other-project compute was stopped with checkpoints retained. Do not relaunch other-project workloads until the user releases this priority. Main HPC jobs must not be cancelled.\n')
    print(json.dumps(dict(snapshot=str(out),cancelled_workers=len(targets),forced_kill_pids=forced,
        remaining=report['remaining_identified_workers'],data_deleted=False)))

if __name__=='__main__':main()
