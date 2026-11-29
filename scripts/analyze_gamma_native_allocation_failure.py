"""Preserve the terminal allocation error without inferring mechanical instability."""
from pathlib import Path
import hashlib
import json
import re
import subprocess
import zipfile
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[1]


def main():
    catalog=json.loads((ROOT/'results/server_bundles/manifest_20261105T180709Z.json').read_text())
    row=next(r for r in catalog['archives'] if r['phase']=='gamma_Li3PO4' and r.get('kind')=='polymorph_GPU_continuation_completed_stages')
    archive=ROOT/'results/server_bundles'/row['file']
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=row['sha256'] or not row['terminal_failure_raw_retained']:raise ValueError('Terminal failure archive differs')
    prefix='campaigns/polymorph_relax_continuation_v1/gamma_Li3PO4/job_194844/'
    with zipfile.ZipFile(archive) as z:
        status=json.loads(z.read(prefix+'status.json'));text=z.read(prefix+'elastic0/OUTCAR').decode(errors='replace')
        if status['stage']!='failed_requires_review':raise ValueError('Expected authoritative terminal failure')
        match=re.search(r'Could not allocate wavefunction on mpi rank\s+(\d+)\s+of size:\s+(\d+)\s+MB',text)
        if not match:raise ValueError('Allocation failure identity differs')
        try:ET.fromstring(z.read(prefix+'elastic0/vasprun.xml'));closed=True
        except ET.ParseError:closed=False
        completed_tensor='TOTAL ELASTIC MODULI (kBar)' in text
    command='sacct -j 194844 --format=JobID,State,ExitCode,Elapsed,MaxRSS,MaxVMSize,NodeList -n -P'
    observation=subprocess.run(['ssh','-o','BatchMode=yes','battery-server',command],capture_output=True,text=True,check=True).stdout
    records=[line.split('|') for line in observation.splitlines() if line.strip()]
    batch=next(r for r in records if r[0]=='194844.batch')
    if batch[1]!='FAILED' or batch[2]!='1:0' or not batch[4].endswith('K'):raise ValueError('Scheduler terminal state differs')
    peak_KiB=float(batch[4][:-1])
    report=dict(job=194844,state='FAILED',exit_code='1:0',hostname=batch[6],source_archive=row,
        actual_VASP_error=match.group(0),failed_additional_wavefunction_MB=int(match.group(2)),
        MaxRSS_reported=batch[4],MaxRSS_GiB=peak_KiB/1024**2,
        MaxVMSize_reported=batch[5],complete_elastic_XML=closed,completed_native_tensor_present=completed_tensor,
        interpretation='Wavefunction memory-allocation failure; high host RSS supports host-memory pressure. Device-memory exhaustion alone is not proven.',
        mechanical_instability_proven=False,Cij_admitted=False,parent_relaxation_invalidated=False,
        GPU_workflow_parity_invalidated=False,original_failed_stage_retained=True,
        native_retry_submitted=False,recovery_submission_receipt='results/gamma_finite_strain_GPU_submission_v1.json')
    if closed or completed_tensor:raise ValueError('A complete tensor exists: inspect before classifying missing result')
    out=ROOT/'results/gamma_native_failure_194844';out.mkdir(exist_ok=False)
    (out/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False));(out/'sacct.txt').write_text(observation)
    (out/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes());print(json.dumps(report))


if __name__=='__main__':main()
