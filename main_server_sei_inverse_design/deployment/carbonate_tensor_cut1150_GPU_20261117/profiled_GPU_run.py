from pathlib import Path
from datetime import datetime,timezone
import os,re,json,threading
from run_bulk_pilot import run
def save(p,v):
 tmp=p.with_suffix(p.suffix+".tmp");tmp.write_text(json.dumps(v,indent=2));tmp.replace(p)

def run_profiled(folder,position,potcar,binary):
    """Observe only our own VASP descendants; do not alter runtime or affinity."""
    samples=[];stop=threading.Event()
    def sample():
        while not stop.is_set():
            pending=[os.getpid()];seen=set()
            while pending:
                pid=pending.pop()
                if pid in seen:continue
                seen.add(pid);proc=Path('/proc')/str(pid)
                try:
                    pending.extend(map(int,(proc/'task'/str(pid)/'children').read_text().split()))
                    if (proc/'cwd').resolve()!=folder.resolve() or (proc/'exe').resolve()!=binary.resolve():continue
                    text=(proc/'status').read_text();fields={}
                    for key in ['VmRSS','VmHWM','VmSize']:
                        m=re.search(r'^'+key+r':\s*([0-9]+)\s+kB',text,re.M)
                        if m:fields[key+'_KiB']=int(m[1])
                    meminfo=Path('/proc/meminfo').read_text();available=re.search(r'^MemAvailable:\s*([0-9]+)\s+kB',meminfo,re.M)
                    if available:fields['node_MemAvailable_KiB']=int(available.group(1))
                    try:
                        for line in (proc/'cgroup').read_text().splitlines():
                            _,controllers,relative=line.split(':',2)
                            if 'memory' not in controllers.split(','):continue
                            group=Path('/sys/fs/cgroup/memory')/relative.lstrip('/')
                            for filename,key in [('memory.usage_in_bytes','cgroup_memory_current_bytes'),('memory.max_usage_in_bytes','cgroup_memory_peak_bytes'),('memory.limit_in_bytes','cgroup_memory_limit_bytes')]:
                                value=(group/filename).read_text().strip()
                                if value.isdecimal():fields[key]=int(value)
                    except (OSError,ValueError):pass
                    samples.append(dict(utc=datetime.now(timezone.utc).isoformat(),pid=pid,**fields))
                    if len(samples)%4==0:save(folder/'resident_memory_samples.json',samples)
                except (OSError,ProcessLookupError,ValueError):continue
            stop.wait(5)
    worker=threading.Thread(target=sample,daemon=True);worker.start()
    try:return run(folder,position,potcar)
    finally:stop.set();worker.join();save(folder/'resident_memory_samples.json',samples)
