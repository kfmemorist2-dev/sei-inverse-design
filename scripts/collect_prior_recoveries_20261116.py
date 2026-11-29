"""Audit prior completed recovery arrays before scheduling additional DFT."""
import json,subprocess,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parents[1]
def collect(item):
    batch,index=item;dest=ROOT/'results/prior_recovery_collection_20261116';dest.mkdir(exist_ok=True)
    log=dest/f'{batch}_{index}.txt'
    with log.open('w',encoding='utf-8') as output:
        result=subprocess.run([sys.executable,str(ROOT/'scripts/collect_crystal_cohort_array_v1.py'),'--recovery-batch',batch,'--index',str(index)],cwd=ROOT,stdout=output,stderr=subprocess.STDOUT)
    return dict(batch=batch,index=index,exit_code=result.returncode,log=log.relative_to(ROOT).as_posix())
def main():
    items=[('convergence',i) for i in range(6)]+[('carbonate_sulfate',i) for i in range(2)]
    with ThreadPoolExecutor(max_workers=3) as pool:rows=list(pool.map(collect,items))
    (ROOT/'results/prior_recovery_collection_20261116/summary.json').write_text(json.dumps(rows,indent=2),encoding='utf-8')
    print(json.dumps(rows))
if __name__=='__main__':main()
