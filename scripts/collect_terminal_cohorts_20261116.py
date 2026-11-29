"""Collect completed GPU sources once; keep numerical failures for cause review."""
import json,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def main():
    rows=[];dest=ROOT/'results/terminal_cohort_collection_20261116';dest.mkdir(exist_ok=True)
    for line in (ROOT/'results/cohort_terminal_accounting_20261116.txt').read_text(encoding='utf-8-sig').splitlines():
        values=line.split('|')
        if len(values)<5 or values[2:4]!=['COMPLETED','0:0']:continue
        alias,job=values[:2];array,index=map(int,alias.split('_'))
        wave={196092:5,196096:4}.get(array)
        if wave is None:raise ValueError('Unrecognized completed source array')
        analysis=ROOT/f'results/crystal_cohort_GPU_wave{wave}_raw/job{job}/analysis.json'
        if analysis.exists() and json.loads(analysis.read_bytes()).get('raw_level1_parent_and_controls_audit_passed'):
            rows.append(dict(wave=wave,index=index,job=job,state='retained_accepted_raw_audit'));continue
        log=dest/f'wave{wave}_index{index}_job{job}.txt'
        with log.open('w',encoding='utf-8') as output:
            result=subprocess.run([sys.executable,str(ROOT/'scripts/collect_crystal_cohort_array_v1.py'),'--wave',str(wave),'--index',str(index)],cwd=ROOT,stdout=output,stderr=subprocess.STDOUT)
        rows.append(dict(wave=wave,index=index,job=job,collector_exit_code=result.returncode,log=log.relative_to(ROOT).as_posix(),state='raw_audit_accepted' if analysis.exists() else 'requires_output_or_numerical_review'))
        (dest/'progress.json').write_text(json.dumps(rows,indent=2),encoding='utf-8')
    (dest/'progress.json').write_text(json.dumps(rows,indent=2),encoding='utf-8')
    print(json.dumps(dict(completed_sources=len(rows),accepted=sum(r['state'] in ('retained_accepted_raw_audit','raw_audit_accepted') for r in rows),requires_review=sum(r['state']=='requires_output_or_numerical_review' for r in rows))))
if __name__=='__main__':main()
