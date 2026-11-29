import json,subprocess,hashlib,zipfile
from pathlib import Path,PurePosixPath
from audit_closed_level1_GPU_case_v1 import ROOT,audit_case
def main():
    folder=ROOT/'results/LiH_reference_raw_20261117';folder.mkdir(exist_ok=True)
    scheduler=subprocess.check_output(['ssh','battery-server','sacct -X -j 196097 -n -P -o JobID,JobIDRaw,State,ExitCode,NodeList'],text=True)
    rows=[r.split('|') for r in scheduler.splitlines() if r.split('|')[1:2]==['196097']]
    assert len(rows)==1 and rows[0][2:4]==['COMPLETED','0:0']
    for name in ('job196097.json','job196097.zip'):
        if not (folder/name).exists():subprocess.run(['scp','battery-server:<HPC_ROOT>/sei_inverse_design/bundles/LiH_contact_reference_GPU_v1/'+name,str(folder/name)],check=True)
    receipt=json.loads((folder/'job196097.json').read_bytes());archive=folder/'job196097.zip'
    assert receipt['source_job']==receipt['array_job']==196097 and receipt['index']==0 and receipt['worker_exit_code']==0
    assert archive.stat().st_size==receipt['bytes'] and hashlib.sha256(archive.read_bytes()).hexdigest()==receipt['sha256']
    with zipfile.ZipFile(archive) as z:
        names=z.namelist();assert len(names)==len(set(names))
        assert not any(PurePosixPath(n).is_absolute() or '..' in PurePosixPath(n).parts or PurePosixPath(n).name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'} for n in names)
        state=json.loads(z.read('campaigns/LiH_contact_reference_GPU_v1/LiH_rocksalt/job_196097/status.json'))
    receipt.update(case='LiH_rocksalt',reference_family='LiH',local_file=archive.relative_to(ROOT).as_posix(),scheduler_node=rows[0][4],scheduler_row='|'.join(rows[0]),transfer_SHA_and_length_verified=True,licensed_payload_included=False)
    path=folder/'collection_receipt.json';path.write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    if state['stage']!='closed_parent_requires_independent_raw_audit':
        print(json.dumps(dict(stage=state['stage'],parent_admitted=False)));return
    report=audit_case(ROOT,path)
    (folder/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8');(folder/'analysis.executed_analyzer.py').write_bytes((ROOT/'scripts/audit_closed_level1_GPU_case_v1.py').read_bytes())
    print(json.dumps(dict(case=report['case'],accepted=report['raw_level1_parent_and_controls_audit_passed'],final_reference=report['final_reference'])))
if __name__=='__main__':main()
