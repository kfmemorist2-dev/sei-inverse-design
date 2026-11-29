"""Amend the held, never-started repair queue; bind all revised package bytes."""
import hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    failures_path=ROOT/'results/cohort_failure_inventory_20261116.json'
    failures=json.loads(failures_path.read_bytes())
    for row in failures:
        if row['case'].startswith('SnS_'):
            raw=ROOT/'results'/f"{row['case']}_failed_relax_stdout_20261116.txt"
            evidence=[s.strip() for s in raw.read_text().splitlines() if 'ERROR EDDIAG' in s]
            assert len(evidence)==1
            row.update(fatal_evidence=evidence[0],fatal_stdout_sha256=sha(raw))
    failures_path.write_text(json.dumps(failures,indent=2),encoding='utf-8')
    queue=ROOT/'deployment/sei_continuous_GPU_20261116/tasks.json'
    config=json.loads(queue.read_bytes())
    for wave in (4,5):
        package=ROOT/'deployment'/f'sei_cause_repair_wave{wave}_20261116'
        cfg=json.loads((package/'manifest.json').read_bytes())
        for e in cfg['materials']:
            row=next(r for r in failures if r['case']==e['case'])
            e['repair_source']=row
            e['repair_ALGO']='All' if any(x in row.get('fatal_evidence','') for x in ('ZHEGV failed','ZHEEV failed')) else 'Normal'
        p=package/'run_crystal_cohort_level1_GPU_v1.py'
        s=p.read_text()
        needle="            (folder/'INCAR').write_text"
        assert needle in s
        s=s.replace(needle,"            if fields['ALGO']=='All':fields.update(TIME=.05)\n"+needle)
        needle="            if consecutive>=2:break\n        parent_passed="
        assert needle in s
        s=s.replace(needle,"            if consecutive>=2:break\n        else:\n            state.update(stage='parent_requires_further_relaxation',parent=result,consecutive_parent_gates=consecutive);save(work/'status.json',state);return\n        parent_passed=")
        compile(s,str(p),'exec');p.write_text(s,encoding='utf-8',newline='\n')
        cfg['revision']='prestart_cause_and_consecutive_gate_fix_20261116'
        cfg['files']={p.relative_to(package).as_posix():sha(p) for p in package.rglob('*') if p.is_file() and p.name!='manifest.json' and '__pycache__' not in p.parts}
        (package/'manifest.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
        for task in config['tasks']:
            if task['package']!=package.name:continue
            e=cfg['materials'][task['index']]
            task['manifest_sha256']=sha(package/'manifest.json')
            task['remedy']['ALGO']=e['repair_ALGO']
            task['cause_evidence']=e['repair_source'].get('fatal_evidence',e['repair_source']['error'])
    queue.write_text(json.dumps(config,indent=2),encoding='utf-8')
    print('17 held repair tasks rebound; no running input mutated')
if __name__=='__main__':main()
