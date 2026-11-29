"""Prove all original endpoint requests retain an actual output or scheduled canonical call."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib
import json
import subprocess
ROOT=Path(__file__).resolve().parents[1]

def main():
    config_path=ROOT/'campaigns/remaining_transport_classes_v1/manifest.json';config=json.loads(config_path.read_text())
    recovery=json.loads((ROOT/'results/remaining_transport_pending_recovery_v1.json').read_text())
    aliases=json.loads((ROOT/'results/remaining_transport_endpoint_aliases_v1.json').read_text())
    registry=json.loads((ROOT/'config/job_registry.json').read_text(encoding='utf-8'))
    audit_path=ROOT/registry['remaining_transport_latest_endpoint_audit'];audit=json.loads(audit_path.read_text())
    if hashlib.sha256(config_path.read_bytes()).hexdigest()!=recovery['source_manifest_sha256'] or aliases['source_manifest_sha256']!=recovery['source_manifest_sha256']:raise ValueError('Immutable request set differs')
    raw=subprocess.check_output(['ssh','battery-server','squeue -r -h -u hpc_user -o "%i|%T"'],text=True)
    state=dict(line.strip().split('|') for line in raw.splitlines() if line.strip())
    inventory=[]
    for i in range(2*len(config['cases'])):
        case=config['cases'][i//2]['case'];endpoint=['initial','final'][i%2]
        actual=next((r for r in audit['closed_endpoints'] if r['case']==case and r['endpoint']==endpoint and r['endpoint_accepted']),None)
        if actual:
            inventory.append(dict(index=i,case=case,endpoint=endpoint,status='accepted_exact_canonical_reuse' if actual.get('reused_exact_canonical_output') else 'accepted_actual_raw',XML_sha256=actual['XML_sha256'],source_directory=actual['source_directory']));continue
        alias=next((r for r in aliases['aliases'] if r['target_case']==case and r['target_endpoint']==endpoint),None)
        parent=alias['canonical_array_parent'] if alias else recovery['recovery_array'] if i in recovery['resubmitted_required_unique_indices'] else 194842
        index=alias['canonical_array_index'] if alias else i;job=str(parent)+'_'+str(index)
        observed=state.get(job)
        if observed not in ['PENDING','RUNNING','COMPLETING']:raise ValueError('Missing actual scheduled/closed request '+str(i)+'; canonical '+job+' state='+str(observed))
        inventory.append(dict(index=i,case=case,endpoint=endpoint,status='canonical_output_still_required' if alias else 'actual_scheduled_call',job=job,observed_scheduler_state=observed))
    out=ROOT/'results/remaining_transport_coverage_audit_v1.json'
    report=dict(created_utc=datetime.now(timezone.utc).isoformat(),all_original_16_requests_covered=len(inventory)==16,inventory=inventory,
        actual_scheduler_expanded_snapshot=raw,raw_endpoint_audit=str(audit_path.relative_to(ROOT)),
        raw_endpoint_audit_sha256=hashlib.sha256(audit_path.read_bytes()).hexdigest(),
        analyzer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        limitation='Coverage is not scientific completion. Pending canonical aliases remain unvalidated; actual paired NEB admission and barriers are still required.')
    out.write_text(json.dumps(report,indent=2));print(json.dumps(report))

if __name__=='__main__':main()
