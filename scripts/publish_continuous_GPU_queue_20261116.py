"""Publish the held prestart queue atomically and retain the real Slurm receipt."""
import hashlib,json,subprocess,sys
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[1];REMOTE='<HPC_ROOT>/sei_inverse_design'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    queue=ROOT/'deployment/sei_continuous_GPU_20261116';path=queue/'tasks.json';config=json.loads(path.read_bytes())
    references={(t['package'],t['material']):t['id'] for t in config['tasks'] if t.get('property')=='relaxed_ion_native_elastic_tensor' and t['point']['label']=='base015'}
    for t in config['tasks']:
        if t.get('property')=='relaxed_ion_native_elastic_tensor' and t['point']['label']!='base015':t['depends_on']=references[t['package'],t['material']]
    path.write_text(json.dumps(config,indent=2),encoding='utf-8')
    subprocess.run([sys.executable,str(ROOT/'scripts/validate_continuous_GPU_inputs_20261116.py')],cwd=ROOT,check=True)
    live=subprocess.check_output(['ssh','battery-server','squeue -j 196891 -h -o "%i|%T|%R"'],text=True)
    if not live.strip() or any('|PENDING|' not in line for line in live.splitlines()):raise RuntimeError('Prestart held queue required; do not mutate executing worker')
    for name in sorted({t['package'] for t in config['tasks']}):
        subprocess.run(['scp','-r',str(ROOT/'deployment'/name),'battery-server:'+REMOTE+'/deployment/'],check=True)
    subprocess.run(['scp',str(queue/'worker.py'),'battery-server:'+REMOTE+'/deployment/sei_continuous_GPU_20261116/worker.py'],check=True)
    subprocess.run(['scp',str(path),'battery-server:'+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.next.json'],check=True)
    subprocess.run(['ssh','battery-server','mv '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.next.json '+REMOTE+'/deployment/sei_continuous_GPU_20261116/tasks.json'],check=True)
    files=['deployment/sei_continuous_GPU_20261116/tasks.json','deployment/sei_continuous_GPU_20261116/worker.py']
    files+=['deployment/'+name+'/manifest.json' for name in sorted({t['package'] for t in config['tasks']})]
    hashes=subprocess.check_output(['ssh','battery-server','sha256sum '+' '.join(REMOTE+'/'+name for name in files)],text=True)
    remote={line.split()[1].removeprefix(REMOTE+'/'):line.split()[0] for line in hashes.splitlines()}
    if remote!={name:sha(ROOT/name) for name in files}:raise ValueError('Remote manifest/worker transfer mismatch')
    subprocess.run(['ssh','battery-server','scontrol release 196891'],check=True)
    status=subprocess.check_output(['ssh','battery-server','scontrol show job 196891; squeue -j 196891 -h -o "%i|%T|%M|%R"'],text=True)
    (ROOT/'results/continuous_GPU_submission_status_20261116.txt').write_text(status,encoding='utf-8')
    receipt=dict(published_utc=datetime.now(timezone.utc).isoformat(),job=196891,array='0-5%6',internal_tasks=len(config['tasks']),repair_tasks=sum(t.get('property')!='relaxed_ion_native_elastic_tensor' for t in config['tasks']),elastic_parents=len(references),elastic_points=sum(t.get('property')=='relaxed_ion_native_elastic_tensor' for t in config['tasks']),gpus_per_worker=1,max_GPU_workers=6,partition='gpu',fixed_node_restriction=False,fixed_GPU_index=False,exclusive_node=False,CPU_DFT_fallback=False,task_manifest_sha256=sha(path),worker_sha256=sha(queue/'worker.py'),remote_small_file_hashes_verified=remote,scientific_result_admission=False)
    receipt_path=ROOT/'results/sei_continuous_GPU_20261116_submission.json'
    if receipt_path.exists():
        previous=receipt_path.with_name('sei_continuous_GPU_20261116_submission_previous_'+sha(receipt_path)[:12]+'.json')
        if not previous.exists():previous.write_bytes(receipt_path.read_bytes())
    receipt_path.write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps({k:v for k,v in receipt.items() if k!='remote_small_file_hashes_verified'}))
if __name__=='__main__':main()
