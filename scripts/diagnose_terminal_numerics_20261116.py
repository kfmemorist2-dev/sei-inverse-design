"""Distinguish numerical nonclosure from process failure using retained raw archives."""
import hashlib,json,zipfile,xml.etree.ElementTree as ET
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def main():
    progress=json.loads((ROOT/'results/terminal_cohort_collection_20261116/progress.json').read_bytes());rows=[]
    for row in progress:
        if row['state']!='requires_output_or_numerical_review':continue
        dest=ROOT/f"results/crystal_cohort_GPU_wave{row['wave']}_raw/job{row['job']}";receipt=json.loads((dest/'collection_receipt.json').read_bytes());archive=ROOT/receipt['local_file']
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=receipt['sha256']:raise ValueError('Source archive differs')
        prefix=f"campaigns/crystal_level1_GPU_wave{row['wave']}_v1/{receipt['case']}/job_{row['job']}/"
        with zipfile.ZipFile(archive) as z:
            state=json.loads(z.read(prefix+'status.json'))
            result=json.loads(z.read(prefix+('result.json' if prefix+'result.json' in z.namelist() else 'partial_result.json')))
            entry=result.get('source',state['source']);deltas=[]
            for point in result['points']:
                xml=ET.fromstring(z.read(prefix+point['label']+'/vasprun.xml'));step=xml.findall('calculation')[-1]
                energy={i.attrib['name']:float(i.text) for i in step.findall('energy/i')}
                deltas.append(dict(label=point['label'],free_vs_extrapolated_eV_atom=abs(energy['e_fr_energy']-energy['e_0_energy'])/entry['atoms']))
        causes=[]
        if 'parent_QA_passed' in result and not result['parent_QA_passed']:causes.append('force_or_residual_stress_parent_gate')
        for name,check in result.get('final_controls',{}).items():
            if not check['accepted']:causes.append('final_'+name+'_convergence_gate')
        if any(d['free_vs_extrapolated_eV_atom']>.0001 for d in deltas):causes.append('finite_smearing_free_energy_derivative_semantics')
        if not causes:causes.append(state['stage'] if 'requires_more' in state['stage'] else 'independent_auditor_failure_requires_separate_investigation')
        rows.append(dict(wave=row['wave'],index=row['index'],source_job=int(row['job']),case=receipt['case'],worker_stage=state['stage'],causes=causes,source_archive_sha256=receipt['sha256'],energy_semantics=deltas,final_controls=result.get('final_controls'),parent_QA_passed=result.get('parent_QA_passed'),collector_log=row['log'],scientific_admission=False))
    (ROOT/'results/terminal_numerical_causes_20261116.json').write_text(json.dumps(rows,indent=2),encoding='utf-8');print(json.dumps(dict(numerical_review_cases=len(rows),cases=[dict(case=r['case'],causes=r['causes']) for r in rows])))
if __name__=='__main__':main()
