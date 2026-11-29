"""Collect the registered post-guard terminal snapshot; no parent admission."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,re,subprocess,zipfile

ROOT=Path(__file__).resolve().parents[1]
REMOTE='<HPC_ROOT>/sei_inverse_design/'
TERMINAL={'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    submitted=json.loads((ROOT/'results/Li2SO4_job195006_post_guard_closed_stages_archive_submission.json').read_bytes());source=submitted['source_actual_job'];job=submitted['metadata_archive_job']
    if source!=195006 or submitted['source_alias']!='195006_2':raise ValueError('Specific actual guarded source required')
    accounting=subprocess.check_output(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','battery-server',f'sacct -j {source},{job} --format=JobIDRaw,State,ExitCode,NodeList -n -P'],text=True)
    rows={r[0]:r for line in accounting.splitlines() if len(r:=line.split('|'))>=4}
    if rows.get(str(job),[])[1:3]!=['COMPLETED','0:0']:raise ValueError('Existing metadata archive is not completed; do not resubmit science')
    if str(source) not in rows or rows[str(source)][1].split()[0] not in TERMINAL:raise ValueError('Actual source is not independently confirmed terminal')
    out=ROOT/'results/partial_Level1_raw_evidence'/f'Li2SO4_COD1010467_job{source}_archive{job}';out.mkdir(parents=True,exist_ok=False)
    receipt_path=out/'collection_receipt.json'
    subprocess.run(['scp','battery-server:'+REMOTE+f'bundles/partial_level1_cases/archive_{job}.json',str(receipt_path)],check=True)
    receipt=json.loads(receipt_path.read_bytes());base=REMOTE+'bundles/partial_level1_cases/'
    if receipt['source_job']!=source or receipt['archive_Slurm_job']!=str(job) or receipt['case']!='Li2SO4_COD1010467' or not receipt['closed_stages_only_snapshot'] or receipt['case_closed'] or receipt['scientific_case_accepted'] or receipt['licensed_payload_included']:raise ValueError('Explicit partial-stage snapshot contract differs')
    if not receipt['archive'].startswith(base) or not re.fullmatch(r'[A-Za-z0-9_.-]+\.zip',receipt['archive'][len(base):]):raise ValueError('Unexpected remote scientific archive path')
    archive=out/Path(receipt['archive']).name;subprocess.run(['scp','battery-server:'+receipt['archive'],str(archive)],check=True)
    if archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256']:raise ValueError('Snapshot transfer length/SHA differs')
    with zipfile.ZipFile(archive) as z:
        names=z.namelist()
        if len(names)!=receipt['files'] or len(set(names))!=len(names) or any(Path(n).name in {'POTCAR','WAVECAR','CHG','CHGCAR','WAVEDER'} or '..' in Path(n).parts or n.startswith('/') for n in names):raise ValueError('Unexpected public snapshot members')
    proof=dict(source_actual_job=source,source_accounting_record=rows[str(source)],archive_accounting_record=rows[str(job)],
               login_readonly_sacct_raw=accounting,utc=datetime.now(timezone.utc).isoformat())
    proof_path=out/'source_terminal_scheduler_proof.json';proof_path.write_text(json.dumps(proof,indent=2),encoding='utf-8')
    receipt.update(local_file=archive.relative_to(ROOT).as_posix(),transfer_SHA_and_length_verified=True,
                   source_terminal_scheduler_proof=proof_path.relative_to(ROOT).as_posix(),source_terminal_scheduler_proof_sha256=sha(proof_path.read_bytes()))
    receipt_path.write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    print(json.dumps(dict(source_job=source,archive_job=job,closed_stages=receipt['stages'],parent_admitted=False,receipt=receipt_path.relative_to(ROOT).as_posix())))

if __name__=='__main__':main()
