"""Query public experimental crystal metadata; keep every source response."""
from pathlib import Path
import json
import requests
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT=Path(__file__).resolve().parents[1]
FORMULAS={'LiF':'F Li','Li2S':'Li2 S','AgF':'Ag F','Ag2S':'Ag2 S',
          'Li2O':'Li2 O','Li3N':'Li3 N','Li2CO3':'C Li2 O3','Li3PO4':'Li3 O4 P'}

def query(item):
    phase, formula=item
    d=ROOT/'inputs/cod'; d.mkdir(parents=True,exist_ok=True)
    target=d/f'{phase}_query.json'
    if target.exists(): j=json.loads(target.read_text())
    else:
        r=requests.get('https://www.crystallography.net/cod/result',
                       params={'formula':formula,'format':'json'},timeout=(15,40))
        r.raise_for_status(); j=r.json()
        target.write_text(json.dumps(j,indent=2,ensure_ascii=False),encoding='utf-8')
    summary=[{k:x.get(k) for k in ['file','sgNumber','a','b','c','celltemp','cellpressure','title','year']} for x in j]
    return phase,summary

if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    summaries={}
    with ThreadPoolExecutor(max_workers=4) as pool:
        pending={pool.submit(query,item):item[0] for item in FORMULAS.items()}
        for future in as_completed(pending):
            try:
                phase,j=future.result()
                summaries[phase]=j
                print(phase,len(j),'records',flush=True)
            except requests.RequestException as exc:
                summaries[pending[future]]={'error':str(exc)}
                print(pending[future],'query failed; other phases retained',flush=True)
    (ROOT/'results/cod_query_summary.json').write_text(
        json.dumps(summaries,ensure_ascii=False,indent=2),encoding='utf-8')
