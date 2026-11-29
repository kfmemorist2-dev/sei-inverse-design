"""Cancel only provably identical PENDING endpoint calls; retain canonical science."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib
import json
import subprocess
ROOT=Path(__file__).resolve().parents[1]

def signature(row,endpoint):
    return (row['phase'],row['charge_e'],row['NELECT'],row['atoms'],row['ENCUT_eV'],tuple(row['kmesh']),
        row['parent_archive']['sha256'],row['files']['perfect_reference_POSCAR'],
        tuple(row['files'][endpoint+'/'+name] for name in ['POSCAR','INCAR','KPOINTS']))

def main():
    if (ROOT/'results/remaining_transport_pending_deduplication_v1.json').exists():
        raise RuntimeError('Historical one-shot operation already recorded. Do not repeat: this Slurm version cancels the whole unexpanded pending group when a filtered member is named. Required unique endpoints were recovered in array194901; use the recovery receipt and canonical alias audit.')
    config_path=ROOT/'campaigns/remaining_transport_classes_v1/manifest.json';config=json.loads(config_path.read_text())
    audit_path=ROOT/'results/remaining_transport_endpoint_audits/20261106T000237Z/analysis.json'
    audit=json.loads(audit_path.read_text());groups={};items={}
    for i,row in enumerate(config['cases']):
        for j,endpoint in enumerate(['initial','final']):
            index=2*i+j;items[index]=(row,endpoint)
            for name in ['POSCAR','INCAR','KPOINTS']:
                p=ROOT/'campaigns/remaining_transport_classes_v1'/row['case']/endpoint/name
                if hashlib.sha256(p.read_bytes()).hexdigest()!=row['files'][endpoint+'/'+name]:raise ValueError('Frozen local inputs changed')
            groups.setdefault(signature(row,endpoint),[]).append(index)
    plan=[]
    for indices in groups.values():
        if len(indices)<2:continue
        canonical=min(indices);row,endpoint=items[canonical]
        closed=next((r for r in audit['closed_endpoints'] if r['case']==row['case'] and r['endpoint']==endpoint and r['endpoint_accepted']),None)
        if closed:
            if closed['input_sha256']!={name:row['files'][endpoint+'/'+name] for name in ['POSCAR','INCAR','KPOINTS']}:raise ValueError('Actual canonical inputs differ')
        for index in indices:
            if index==canonical:continue
            dest,dest_endpoint=items[index]
            job='194842_'+str(index)
            # Expand the named array member: query returns PENDING/RUNNING even
            # when the scheduler otherwise compresses the pending index range.
            state=subprocess.check_output(['ssh','battery-server','squeue -h -j '+job+' -o %T'],text=True).strip()
            if state!='PENDING':
                plan.append(dict(target_array_index=index,action='preserved_existing_state',observed_state=state));continue
            canonical_state=subprocess.check_output(['ssh','battery-server','sacct -X -j 194842_'+str(canonical)+' --format=State -n -P'],text=True).strip()
            if closed is None and canonical_state not in ['PENDING','RUNNING']:raise ValueError('Unclosed canonical call is not scheduled/live')
            # This recheck is immediately before mutation. A task that starts
            # during observation is preserved by scancel's --state=PENDING filter.
            mutation=subprocess.run(['ssh','battery-server','scancel --state=PENDING '+job],text=True,capture_output=True,check=True)
            terminal=subprocess.check_output(['ssh','battery-server','sacct -X -j '+job+' --format=State -n -P'],text=True).strip()
            plan.append(dict(target_array_index=index,target_case=dest['case'],target_endpoint=dest_endpoint,
                canonical_array_index=canonical,canonical_case=row['case'],canonical_endpoint=endpoint,
                action='pending_exact_duplicate_cancellation_requested',observed_after=terminal,
                source_validation='closed_actual_raw_endpoint_accepted' if closed else 'canonical_output_still_required_not_admitted',
                canonical_raw_source=closed,immutable_input_hashes={name:row['files'][endpoint+'/'+name] for name in ['POSCAR','INCAR','KPOINTS']},
                canonical_final_result_required=True,NEB_ready=False))
    report=dict(created_utc=datetime.now(timezone.utc).isoformat(),array_parent=194842,
        campaign_manifest_sha256=hashlib.sha256(config_path.read_bytes()).hexdigest(),entries=plan,
        live_scientific_jobs_cancelled=False,independent_new_DFT_labels_created=False,
        policy='Exact input/PAW phase/parent/quantum-state duplicates only. Pending-only scheduler filter preserves tasks that race into RUNNING. Future pair materialization must resolve the canonical actual output and audit it; a pending alias is not a completed endpoint.')
    out=ROOT/'results/remaining_transport_pending_deduplication_v1.json';out.write_text(json.dumps(report,indent=2))
    print(json.dumps(report))

if __name__=='__main__':main()
